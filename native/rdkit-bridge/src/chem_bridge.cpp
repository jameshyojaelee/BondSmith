// chem_bridge.cpp - BondSmith libchem_rdkit pure extern "C" facade (MIT).
//
// Wraps pinned static RDKit + Schrodinger CoordGen + IUPAC InChI behind the C ABI
// declared in include/chem_bridge.h. Design rules:
//   * no C++ exception ever escapes an exported function (unwinding into Rust is UB);
//   * every heap pointer handed out is malloc'd here and freed here;
//   * JSON numbers are formatted with integer arithmetic, never printf/iostreams, so a
//     host process that calls setlocale() (GTK does) cannot turn "1.5" into "1,5".

#include "chem_bridge.h"

#include <Geometry/Transform3D.h>
#include <GraphMol/CIPLabeler/CIPLabeler.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/CoordGen.h>
#include <GraphMol/Depictor/RDDepictor.h>
#include <GraphMol/Descriptors/MolDescriptors.h>
#include <GraphMol/DistGeomHelpers/Embedder.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/FileWriters.h>
#include <GraphMol/ForceFieldHelpers/MMFF/MMFF.h>
#include <GraphMol/ForceFieldHelpers/UFF/AtomTyper.h>
#include <GraphMol/ForceFieldHelpers/UFF/UFF.h>
#include <GraphMol/GraphMol.h>
#include <GraphMol/MolAlign/AlignMolecules.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/inchi.h>
#include <RDGeneral/ControlCHandler.h>
#include <RDGeneral/FileParseException.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/versions.h>
#include <boost/version.hpp>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <locale>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#ifndef CHEM_BRIDGE_RDKIT_VERSION
#error "CHEM_BRIDGE_RDKIT_VERSION must be defined by the build"
#endif
#ifndef CHEM_BRIDGE_COMPONENTS_JSON
#error "CHEM_BRIDGE_COMPONENTS_JSON must be defined by the build"
#endif

static_assert(CHEM_BRIDGE_ABI_VERSION == 1u, "update the JSON schema docs when bumping the ABI");

namespace {

// ---------------------------------------------------------------------------
// Errors

struct BridgeError : std::runtime_error {
  int32_t status;
  BridgeError(int32_t s, const std::string &msg) : std::runtime_error(msg), status(s) {}
};

// RDKit global state lock: serializes CoordGen (not documented as reentrant),
// IUPAC InChI (global state + rCleanUp SubstructMatch), CIP labeling, RDKit Depictor,
// and 3D conformer embedding/deduplication (ControlCHandler SIGINT/d_gotSignal,
// RDLog::LogStateSetter, and MolAlign::details::symmetrizeTerminalAtoms).
std::mutex g_rdkit_global_mutex;
std::once_flag g_log_once;

void quiet_rdkit_logs() {
  // RDKit writes parse/sanitization chatter to stderr; errors are returned to the
  // caller instead.
  std::call_once(g_log_once, [] { boost::logging::disable_logs("rdApp.*"); });
}

// Serializes RDKit calls that touch unsynchronized process-global state
// (ControlCHandler's SIGINT handler & d_gotSignal, RDLog::LogStateSetter, and
// MolAlign::details::symmetrizeTerminalAtoms) and restores both the host's
// SIGINT handler and quiet log settings on scope exit.
// Member destruction order: ~RdkitGlobalGuard() body -> ~sigint_guard -> ~lock.
struct RdkitGlobalGuard {
  std::lock_guard<std::mutex> lock;
  RDKit::ControlCHandler sigint_guard;
  RdkitGlobalGuard() : lock(g_rdkit_global_mutex) {}
  ~RdkitGlobalGuard() { boost::logging::disable_logs("rdApp.*"); }
  RdkitGlobalGuard(const RdkitGlobalGuard &) = delete;
  RdkitGlobalGuard &operator=(const RdkitGlobalGuard &) = delete;
};

char *dup_cstr_n(const char *s, size_t len) noexcept {
  if (s == nullptr) return nullptr;
  char *p = static_cast<char *>(std::malloc(len + 1));
  if (p != nullptr) {
    if (len > 0) std::memcpy(p, s, len);
    p[len] = '\0';
  }
  return p;
}

char *dup_cstr(const char *s) noexcept {
  return s != nullptr ? dup_cstr_n(s, std::strlen(s)) : nullptr;
}

char *dup_cstr(const std::string &s) noexcept { return dup_cstr_n(s.data(), s.size()); }

void set_err(char **out_err, const char *msg) noexcept {
  if (out_err != nullptr) {
    *out_err = dup_cstr(msg);
  }
}

void set_err_prefixed(char **out_err, const char *prefix, const char *detail) noexcept {
  if (out_err == nullptr) return;
  const size_t plen = prefix != nullptr ? std::strlen(prefix) : 0;
  const size_t dlen = detail != nullptr ? std::strlen(detail) : 0;
  char *p = static_cast<char *>(std::malloc(plen + dlen + 1));
  if (p == nullptr) {
    *out_err = nullptr;
    return;
  }
  if (plen > 0) std::memcpy(p, prefix, plen);
  if (dlen > 0) std::memcpy(p + plen, detail, dlen);
  p[plen + dlen] = '\0';
  *out_err = p;
}

// Strict RFC 3629 UTF-8 validator for C ABI inputs.
bool is_valid_utf8(const char *s) noexcept {
  if (s == nullptr) return false;
  const auto *p = reinterpret_cast<const unsigned char *>(s);
  while (*p != 0) {
    const unsigned char c = *p;
    if (c <= 0x7F) {
      ++p;
    } else if (c >= 0xC2 && c <= 0xDF) {
      if ((p[1] & 0xC0) != 0x80) return false;
      p += 2;
    } else if (c == 0xE0) {
      if (p[1] < 0xA0 || p[1] > 0xBF || (p[2] & 0xC0) != 0x80) return false;
      p += 3;
    } else if ((c >= 0xE1 && c <= 0xEC) || (c >= 0xEE && c <= 0xEF)) {
      if ((p[1] & 0xC0) != 0x80 || (p[2] & 0xC0) != 0x80) return false;
      p += 3;
    } else if (c == 0xED) {
      if (p[1] < 0x80 || p[1] > 0x9F || (p[2] & 0xC0) != 0x80) return false;
      p += 3;
    } else if (c == 0xF0) {
      if (p[1] < 0x90 || p[1] > 0xBF || (p[2] & 0xC0) != 0x80 || (p[3] & 0xC0) != 0x80) {
        return false;
      }
      p += 4;
    } else if (c >= 0xF1 && c <= 0xF3) {
      if ((p[1] & 0xC0) != 0x80 || (p[2] & 0xC0) != 0x80 || (p[3] & 0xC0) != 0x80) {
        return false;
      }
      p += 4;
    } else if (c == 0xF4) {
      if (p[1] < 0x80 || p[1] > 0x8F || (p[2] & 0xC0) != 0x80 || (p[3] & 0xC0) != 0x80) {
        return false;
      }
      p += 4;
    } else {
      return false;
    }
  }
  return true;
}

// ---------------------------------------------------------------------------
// Locale-independent JSON writer

void append_json_string(std::string &out, const std::string &s) {
  static const char *hex = "0123456789abcdef";
  out.push_back('"');
  for (unsigned char c : s) {
    switch (c) {
      case '"': out += "\\\""; break;
      case '\\': out += "\\\\"; break;
      case '\n': out += "\\n"; break;
      case '\r': out += "\\r"; break;
      case '\t': out += "\\t"; break;
      case '\b': out += "\\b"; break;
      case '\f': out += "\\f"; break;
      default:
        if (c < 0x20) {
          out += "\\u00";
          out.push_back(hex[c >> 4]);
          out.push_back(hex[c & 0xF]);
        } else {
          out.push_back(static_cast<char>(c));
        }
    }
  }
  out.push_back('"');
}

void append_int(std::string &out, long long v) { out += std::to_string(v); }

// Locale-independent fixed-point decimal formatting.
// Uses C++17 std::to_chars where available (Linux, Windows, macOS >= 13.3) with a
// locale::classic() fallback (e.g. macOS 11 deployment target) so arbitrarily large
// finite doubles (1e15..1e308) never overflow signed 64-bit integers on ARM64 or x86-64.
void append_fixed(std::string &out, double v, int decimals) {
  if (!std::isfinite(v)) {
    out += "null";
    return;
  }
  if (v == 0.0) v = 0.0;
  auto append_normalized = [&](const char *begin, size_t len) {
    if (len > 0 && begin[0] == '-') {
      bool all_zero = true;
      for (size_t i = 1; i < len; ++i) {
        if (begin[i] != '0' && begin[i] != '.') {
          all_zero = false;
          break;
        }
      }
      if (all_zero) {
        ++begin;
        --len;
      }
    }
    out.append(begin, len);
  };
#if !defined(__APPLE__) ||                                                       \
    (defined(__ENVIRONMENT_MAC_OS_X_VERSION_MIN_REQUIRED__) &&                   \
     __ENVIRONMENT_MAC_OS_X_VERSION_MIN_REQUIRED__ >= 130300)
  char buf[512];
  const auto res = std::to_chars(buf, buf + sizeof(buf), v, std::chars_format::fixed, decimals);
  if (res.ec == std::errc()) {
    append_normalized(buf, static_cast<size_t>(res.ptr - buf));
    return;
  }
  const auto sci = std::to_chars(buf, buf + sizeof(buf), v, std::chars_format::general);
  if (sci.ec == std::errc()) {
    out.append(buf, static_cast<size_t>(sci.ptr - buf));
    return;
  }
#endif
  std::ostringstream oss;
  oss.imbue(std::locale::classic());
  oss << std::fixed << std::setprecision(decimals) << v;
  const std::string formatted = oss.str();
  append_normalized(formatted.data(), formatted.size());
}

struct JsonObj {
  std::string &out;
  bool first = true;
  explicit JsonObj(std::string &o) : out(o) { out.push_back('{'); }
  void key(const char *k) {
    if (!first) out.push_back(',');
    first = false;
    append_json_string(out, k);
    out.push_back(':');
  }
  void str(const char *k, const std::string &v) { key(k); append_json_string(out, v); }
  void opt_str(const char *k, const std::string &v) {
    key(k);
    if (v.empty()) out += "null"; else append_json_string(out, v);
  }
  void num(const char *k, long long v) { key(k); append_int(out, v); }
  void fixed(const char *k, double v, int d) { key(k); append_fixed(out, v, d); }
  void boolean(const char *k, bool v) { key(k); out += v ? "true" : "false"; }
  void raw(const char *k, const std::string &v) { key(k); out += v; }
  void close() { out.push_back('}'); }
};

// ---------------------------------------------------------------------------
// Chemistry helpers

const char *chiral_tag_name(RDKit::Atom::ChiralType t) {
  switch (t) {
    case RDKit::Atom::CHI_UNSPECIFIED: return "none";
    case RDKit::Atom::CHI_TETRAHEDRAL_CW: return "cw";
    case RDKit::Atom::CHI_TETRAHEDRAL_CCW: return "ccw";
    case RDKit::Atom::CHI_OTHER: return "other";
    default: return "nontetrahedral";
  }
}

const char *bond_type_name(RDKit::Bond::BondType t) {
  switch (t) {
    case RDKit::Bond::SINGLE: return "single";
    case RDKit::Bond::DOUBLE: return "double";
    case RDKit::Bond::TRIPLE: return "triple";
    case RDKit::Bond::QUADRUPLE: return "quadruple";
    case RDKit::Bond::AROMATIC: return "aromatic";
    case RDKit::Bond::DATIVE: return "dative";
    case RDKit::Bond::ZERO: return "zero";
    case RDKit::Bond::HYDROGEN: return "hydrogen";
    default: return "other";
  }
}

const char *bond_stereo_name(RDKit::Bond::BondStereo s) {
  switch (s) {
    case RDKit::Bond::STEREONONE: return "none";
    case RDKit::Bond::STEREOANY: return "any";
    case RDKit::Bond::STEREOZ: return "z";
    case RDKit::Bond::STEREOE: return "e";
    case RDKit::Bond::STEREOCIS: return "cis";
    case RDKit::Bond::STEREOTRANS: return "trans";
    case RDKit::Bond::STEREOATROPCW: return "atrop_cw";
    case RDKit::Bond::STEREOATROPCCW: return "atrop_ccw";
    default: return "other";
  }
}

const char *wedge_name(RDKit::Bond::BondDir d) {
  switch (d) {
    case RDKit::Bond::BEGINWEDGE: return "wedge";
    case RDKit::Bond::BEGINDASH: return "hash";
    case RDKit::Bond::UNKNOWN: return "wavy";
    default: return "none";
  }
}

std::string cip_of(const RDKit::RDProps &obj) {
  std::string code;
  if (obj.getPropIfPresent(RDKit::common_properties::_CIPCode, code)) return code;
  return {};
}

template <typename Fn>
auto rethrow_as_bridge(const char *what, Fn &&fn) -> decltype(fn()) {
  try {
    return fn();
  } catch (const BridgeError &) {
    throw;
  } catch (const RDKit::MolSanitizeException &e) {
    throw BridgeError(CHEM_BRIDGE_ERR_CHEMISTRY, std::string(what) + ": " + e.what());
  } catch (const RDKit::SmilesParseException &e) {
    throw BridgeError(CHEM_BRIDGE_ERR_PARSE, std::string(what) + ": " + e.what());
  } catch (const RDKit::FileParseException &e) {
    throw BridgeError(CHEM_BRIDGE_ERR_PARSE, std::string(what) + ": " + e.what());
  }
}

std::unique_ptr<RDKit::RWMol> parse_smiles(const char *smiles) {
  if (smiles == nullptr || *smiles == '\0') {
    throw BridgeError(CHEM_BRIDGE_ERR_INVALID_ARGUMENT, "empty SMILES");
  }
  if (!is_valid_utf8(smiles)) {
    throw BridgeError(CHEM_BRIDGE_ERR_INVALID_ARGUMENT, "invalid UTF-8 in SMILES");
  }
  return rethrow_as_bridge("SMILES", [&] {
    RDKit::v2::SmilesParse::SmilesParserParams ps;  // sanitize=true, removeHs=true
    auto mol = RDKit::v2::SmilesParse::MolFromSmiles(smiles, ps);
    if (!mol) {
      std::string s(smiles);
      if (s.size() > 200) s = s.substr(0, 200) + "...";
      throw BridgeError(CHEM_BRIDGE_ERR_PARSE, "SMILES parse error: " + s);
    }
    return mol;
  });
}

std::unique_ptr<RDKit::RWMol> parse_molblock(const char *molblock) {
  if (molblock == nullptr || *molblock == '\0') {
    throw BridgeError(CHEM_BRIDGE_ERR_INVALID_ARGUMENT, "empty molblock");
  }
  if (!is_valid_utf8(molblock)) {
    throw BridgeError(CHEM_BRIDGE_ERR_INVALID_ARGUMENT, "invalid UTF-8 in molblock");
  }
  return rethrow_as_bridge("molblock", [&] {
    RDKit::v2::FileParsers::MolFileParserParams ps;
    ps.sanitize = true;
    ps.removeHs = false;  // keep caller's atom indexing 1:1 with the input
    ps.strictParsing = true;
    auto mol = RDKit::v2::FileParsers::MolFromMolBlock(molblock, ps);
    if (!mol) throw BridgeError(CHEM_BRIDGE_ERR_PARSE, "molblock parse error");
    if (mol->getNumAtoms() == 0) throw BridgeError(CHEM_BRIDGE_ERR_PARSE, "molblock has no atoms");
    return mol;
  });
}

// CoordGen's macrocycle builder runs effectively forever on large saturated rings:
// measured on Release_2026_03_6, plain C31..C36 rings take 0.3-1.6 s (and triple-fused
// 32-membered rings take ~780 ms) while holding g_coordgen_mutex, and every plain
// C37..C120 ring (and C40 with one or two substituents) never returns. Molecules whose
// largest SSSR ring has more than 30 atoms are laid out with RDKit's own depictor instead,
// which handles them in ~1 ms without stalling concurrent layout requests.
constexpr size_t kMaxCoordGenRingSize = 30;

size_t largest_sssr_ring(RDKit::RWMol &mol) {
  if (!mol.getRingInfo()->isInitialized()) RDKit::MolOps::findSSSR(mol);
  size_t largest = 0;
  for (const auto &ring : mol.getRingInfo()->atomRings()) {
    largest = std::max(largest, ring.size());
  }
  return largest;
}

enum class LayoutEngine { CoordGen, RdkitDepictor };

LayoutEngine coordgen_layout(RDKit::RWMol &mol) {
  const LayoutEngine engine = largest_sssr_ring(mol) > kMaxCoordGenRingSize
                                  ? LayoutEngine::RdkitDepictor
                                  : LayoutEngine::CoordGen;
  RdkitGlobalGuard global_guard;
  mol.clearConformers();
  if (engine == LayoutEngine::CoordGen) {
    RDKit::CoordGen::CoordGenParams params;  // Schrodinger CoordGen (BSD-3)
    RDKit::CoordGen::addCoords(mol, &params);
  } else {
    RDDepict::Compute2DCoordParameters dp;
    dp.canonOrient = true;
    dp.clearConfs = true;
    dp.forceRDKit = true;  // never re-enter CoordGen via RDDepict::preferCoordGen
    RDDepict::compute2DCoords(mol, dp);
  }
  if (mol.getNumConformers() == 0) {
    throw BridgeError(CHEM_BRIDGE_ERR_INTERNAL, "2D layout produced no conformer");
  }
  // CoordGen can yield NaN/Inf coordinates on 0-heavy-atom hydrogen-only species
  // (e.g. `[HH]` PubChem CID 783, `[H+]` CID 1038). Replace any non-finite
  // conformer cleanly with finite 2D coordinates (1.5 A spacing).
  RDKit::Conformer &conf = mol.getConformer();
  bool has_non_finite = false;
  for (unsigned i = 0; i < mol.getNumAtoms(); ++i) {
    const auto &p = conf.getAtomPos(i);
    if (!std::isfinite(p.x) || !std::isfinite(p.y)) {
      has_non_finite = true;
      break;
    }
  }
  if (has_non_finite) {
    for (unsigned i = 0; i < mol.getNumAtoms(); ++i) {
      conf.setAtomPos(i, RDGeom::Point3D(1.5 * static_cast<double>(i), 0.0, 0.0));
    }
  }
  return engine;
}

void rewedge(RDKit::RWMol &mol) {
  // Drop wedge/hash directions tied to the previous coordinates (keep wavy = unknown),
  // then pick wedges for the current conformer from the perceived chiral tags.
  for (auto bond : mol.bonds()) {
    const auto d = bond->getBondDir();
    if (d == RDKit::Bond::BEGINWEDGE || d == RDKit::Bond::BEGINDASH) {
      bond->setBondDir(RDKit::Bond::NONE);
    }
    bond->clearProp(RDKit::common_properties::_MolFileBondStereo);
    bond->clearProp(RDKit::common_properties::_MolFileBondCfg);
  }
  RDKit::Chirality::wedgeMolBonds(mol, &mol.getConformer());
}

enum class Layout { CoordGen, RdkitDepictor, Input };

Layout layout_of(LayoutEngine e) {
  return e == LayoutEngine::CoordGen ? Layout::CoordGen : Layout::RdkitDepictor;
}

struct InchiResult {
  std::string inchi;
  std::string inchikey;
  int return_code = 0;
  std::string message;
};

InchiResult compute_inchi(const RDKit::ROMol &mol) {
  RDKit::ExtraInchiReturnValues rv;
  InchiResult out;
  {
    RdkitGlobalGuard global_guard;
    out.inchi = RDKit::MolToInchi(mol, rv);
    if (!out.inchi.empty()) out.inchikey = RDKit::InchiToInchiKey(out.inchi);
  }
  out.return_code = rv.returnCode;
  out.message = rv.messagePtr;
  return out;
}

std::string molecule_json(RDKit::RWMol &mol, Layout layout,
                          const InchiResult *precomputed_inchi = nullptr) {
  // 1. IUPAC 2013 CIP labels (new CIPLabeler; overwrites legacy _CIPCode).
  //    assignCIPLabels invokes RDKit::ControlCHandler::reset(), so serialize and restore SIGINT.
  {
    RdkitGlobalGuard global_guard;
    RDKit::CIPLabeler::assignCIPLabels(mol);
  }

  // 2. Identifiers on the sanitized, aromatic form.
  //    When CoordGen replaces 2D coordinates, callers pass `precomputed_inchi` computed
  //    before CoordGen so unspecified double bonds never acquire fabricated /b E/Z stereo.
  const std::string can_smiles = RDKit::MolToSmiles(mol);
  const InchiResult inchi_res = precomputed_inchi ? *precomputed_inchi : compute_inchi(mol);
  const std::string rd_formula = RDKit::Descriptors::calcMolFormula(mol, true, false);
  const double rd_amw = RDKit::Descriptors::calcAMW(mol);
  const double rd_exact = RDKit::Descriptors::calcExactMW(mol);
  const int net_charge = RDKit::MolOps::getFormalCharge(mol);
  std::vector<int> frag_map;
  const unsigned n_frags = RDKit::MolOps::getMolFrags(mol, frag_map);
  const auto stereo = RDKit::Chirality::findPotentialStereo(static_cast<const RDKit::ROMol &>(mol));

  // 3. Kekule copy for drawing (bond orders 1/2/3) and the V3000 molblock.
  RDKit::RWMol kek(mol);
  RDKit::MolOps::Kekulize(kek, false);
  const std::string molblock = RDKit::MolToV3KMolBlock(kek, true, -1, false);
  const RDKit::Conformer &conf = kek.getConformer();

  std::string out;
  out.reserve(4096 + 256 * kek.getNumAtoms());
  JsonObj top(out);
  top.num("abi", CHEM_BRIDGE_ABI_VERSION);
  top.str("layout", layout == Layout::CoordGen        ? "coordgen"
                    : layout == Layout::RdkitDepictor ? "rdkit_depictor"
                                                      : "input");
  top.str("canonical_smiles", can_smiles);
  top.opt_str("inchi", inchi_res.inchi);
  top.opt_str("inchikey", inchi_res.inchikey);
  top.num("inchi_return_code", inchi_res.return_code);
  top.opt_str("inchi_message", inchi_res.message);
  top.str("rdkit_formula", rd_formula);
  top.fixed("rdkit_avg_mw", std::isfinite(rd_amw) ? rd_amw : 0.0, 8);
  top.fixed("rdkit_exact_mw", std::isfinite(rd_exact) ? rd_exact : 0.0, 10);
  top.num("net_charge", net_charge);
  top.num("num_fragments", n_frags);

  top.key("stereo");
  out.push_back('[');
  bool first = true;
  for (const auto &si : stereo) {
    const bool is_atom = si.type == RDKit::Chirality::StereoType::Atom_Tetrahedral ||
                         si.type == RDKit::Chirality::StereoType::Atom_SquarePlanar ||
                         si.type == RDKit::Chirality::StereoType::Atom_TrigonalBipyramidal ||
                         si.type == RDKit::Chirality::StereoType::Atom_Octahedral;
    if (!first) out.push_back(',');
    first = false;
    JsonObj o(out);
    o.str("kind", is_atom ? "atom" : "bond");
    o.num("index", si.centeredOn);
    o.str("specified", si.specified == RDKit::Chirality::StereoSpecified::Specified ? "specified"
                       : si.specified == RDKit::Chirality::StereoSpecified::Unknown ? "unknown"
                                                                                    : "unspecified");
    o.opt_str("cip", is_atom ? cip_of(*mol.getAtomWithIdx(si.centeredOn))
                             : cip_of(*mol.getBondWithIdx(si.centeredOn)));
    o.close();
  }
  out.push_back(']');

  top.key("atoms");
  out.push_back('[');
  for (const auto atom : kek.atoms()) {
    const unsigned i = atom->getIdx();
    if (i > 0) out.push_back(',');
    const auto &p = conf.getAtomPos(i);
    JsonObj a(out);
    a.num("idx", i);
    a.str("symbol", atom->getSymbol());
    a.num("atomic_num", atom->getAtomicNum());
    a.num("isotope", atom->getIsotope());
    a.num("formal_charge", atom->getFormalCharge());
    a.num("num_hs", atom->getTotalNumHs(false));  // implicit + explicit count, not H neighbours
    a.num("num_radical_electrons", atom->getNumRadicalElectrons());
    a.boolean("aromatic", mol.getAtomWithIdx(i)->getIsAromatic());
    a.fixed("x", std::isfinite(p.x) ? p.x : 0.0, 6);
    a.fixed("y", std::isfinite(p.y) ? p.y : 0.0, 6);
    a.opt_str("cip", cip_of(*atom));
    a.str("chiral_tag", chiral_tag_name(atom->getChiralTag()));
    a.close();
  }
  out.push_back(']');

  top.key("bonds");
  out.push_back('[');
  for (const auto bond : kek.bonds()) {
    const unsigned i = bond->getIdx();
    if (i > 0) out.push_back(',');
    JsonObj b(out);
    b.num("idx", i);
    b.num("begin", bond->getBeginAtomIdx());
    b.num("end", bond->getEndAtomIdx());
    b.str("type", bond_type_name(bond->getBondType()));
    b.boolean("aromatic", mol.getBondWithIdx(i)->getIsAromatic());
    b.str("wedge", wedge_name(bond->getBondDir()));
    b.opt_str("cip", cip_of(*bond));
    b.str("stereo", bond_stereo_name(bond->getStereo()));
    b.boolean("crossed", RDKit::Chirality::shouldBeACrossedBond(bond));
    b.close();
  }
  out.push_back(']');

  top.str("molblock_v3000", molblock);
  top.close();
  return out;
}

int bond_order_3d(const RDKit::Bond *bond) {
  if (bond->getIsAromatic()) return 4;
  switch (bond->getBondType()) {
    case RDKit::Bond::SINGLE: return 1;
    case RDKit::Bond::DOUBLE: return 2;
    case RDKit::Bond::TRIPLE: return 3;
    case RDKit::Bond::AROMATIC: return 4;
    default: return 1;
  }
}

struct RankedConformer {
  const RDKit::Conformer *conf;
  double energy_kcal;
  size_t original_idx;
};

constexpr unsigned int kMaxConformerAtoms = 600;
constexpr double kPostMinRmsdThresh = 0.25;  // Angstrom, heavy-atom proper-rotation aligned

std::vector<RDKit::MatchVectType> build_heavy_atom_align_maps(const RDKit::ROMol &mol) {
  std::vector<RDKit::MatchVectType> maps;
  RDKit::RWMol heavy_mol(mol);
  for (unsigned i = 0; i < heavy_mol.getNumAtoms(); ++i) {
    heavy_mol.getAtomWithIdx(i)->setProp<int>("_bs_orig_idx", static_cast<int>(i));
  }
  RDKit::MolOps::RemoveHsParameters rhp;
  RDKit::MolOps::removeHs(heavy_mol, rhp, /*sanitize=*/false);

  if (heavy_mol.getNumAtoms() >= 2) {
    RDKit::RWMol query_mol(heavy_mol);
    RDKit::MolAlign::details::symmetrizeTerminalAtoms(query_mol);
    RDKit::SubstructMatchParameters sssps;
    sssps.maxMatches = 256;
    sssps.uniquify = false;
    sssps.useChirality = false;
    const auto raw_matches = RDKit::SubstructMatch(heavy_mol, query_mol, sssps);
    maps.reserve(raw_matches.size());
    for (const auto &m : raw_matches) {
      if (m.size() != heavy_mol.getNumAtoms()) continue;
      RDKit::MatchVectType mapped;
      mapped.reserve(m.size());
      for (const auto &pair : m) {
        const int q_orig =
            heavy_mol.getAtomWithIdx(static_cast<unsigned>(pair.first))
                ->getProp<int>("_bs_orig_idx");
        const int t_orig =
            heavy_mol.getAtomWithIdx(static_cast<unsigned>(pair.second))
                ->getProp<int>("_bs_orig_idx");
        mapped.emplace_back(q_orig, t_orig);
      }
      maps.push_back(std::move(mapped));
    }
  }

  if (maps.empty()) {
    RDKit::MatchVectType fallback;
    const bool only_heavy = heavy_mol.getNumAtoms() >= 2;
    for (unsigned i = 0; i < mol.getNumAtoms(); ++i) {
      if (only_heavy && mol.getAtomWithIdx(i)->getAtomicNum() == 1) {
        continue;
      }
      fallback.emplace_back(static_cast<int>(i), static_cast<int>(i));
    }
    if (!fallback.empty()) {
      maps.push_back(std::move(fallback));
    }
  }
  return maps;
}

std::vector<RankedConformer> deduplicate_conformers_post_min(
    const RDKit::ROMol &mol, const std::vector<RankedConformer> &sorted_ranked,
    double rmsd_thresh) {
  if (sorted_ranked.size() <= 1 || mol.getNumAtoms() < 2) {
    return sorted_ranked;
  }
  const auto align_maps = build_heavy_atom_align_maps(mol);
  if (align_maps.empty()) {
    return sorted_ranked;
  }

  RDKit::MolAlign::BestAlignmentParams align_params;
  align_params.map = align_maps;
  align_params.numThreads = 1;
  align_params.ignoreHs = false;  // `align_maps` already selects heavy atoms only

  std::vector<RankedConformer> kept;
  kept.reserve(sorted_ranked.size());
  for (const auto &cand : sorted_ranked) {
    const int prb_cid = static_cast<int>(cand.conf->getId());
    bool is_duplicate = false;
    for (const auto &ref : kept) {
      const int ref_cid = static_cast<int>(ref.conf->getId());
      try {
        RDGeom::Transform3D trans;
        RDKit::MatchVectType best_match;
        const double rmsd = RDKit::MolAlign::getBestAlignmentTransform(
            mol, mol, trans, best_match, align_params, prb_cid, ref_cid,
            /*reflect=*/false);
        if (std::isfinite(rmsd) && rmsd < rmsd_thresh) {
          is_duplicate = true;
          break;
        }
      } catch (const RDKit::MolAlign::MolAlignException &) {
        // Treat alignment failure conservatively as non-duplicate so valid embeddings survive.
      }
    }
    if (!is_duplicate) {
      kept.push_back(cand);
    }
  }
  return kept;
}

constexpr double kBoltzmannTempK = 298.15;
// Exact CODATA gas constant R = 8.31446261815324 J/(mol*K) / 4184 J/kcal.
constexpr double kGasConstantKcalMolK = 0.0019872042586408316;

std::string conformer_ensemble_json(const RDKit::ROMol &mol,
                                    const std::vector<RankedConformer> &ranked,
                                    const std::string &method,
                                    const std::string &force_field) {
  const double rt = kGasConstantKcalMolK * kBoltzmannTempK;
  const double min_energy = ranked.front().energy_kcal;

  std::vector<double> rel_energies(ranked.size(), 0.0);
  std::vector<double> weights(ranked.size(), 0.0);
  double weight_sum = 0.0;
  for (size_t i = 0; i < ranked.size(); ++i) {
    const double rel = std::max(0.0, ranked[i].energy_kcal - min_energy);
    rel_energies[i] = rel;
    const double w = std::exp(-rel / rt);
    weights[i] = w;
    weight_sum += w;
  }
  if (weight_sum > 0.0 && std::isfinite(weight_sum)) {
    for (double &w : weights) w /= weight_sum;
  } else if (!weights.empty()) {
    const double uniform = 1.0 / static_cast<double>(weights.size());
    std::fill(weights.begin(), weights.end(), uniform);
  }

  std::string out;
  out.reserve(1024 + ranked.size() * (256 + 96 * mol.getNumAtoms()));
  JsonObj top(out);
  top.str("method", method);
  top.fixed("temperature_k", kBoltzmannTempK, 2);
  top.key("conformers");
  out.push_back('[');
  for (size_t ci = 0; ci < ranked.size(); ++ci) {
    if (ci > 0) out.push_back(',');
    const RDKit::Conformer &conf = *ranked[ci].conf;
    JsonObj cobj(out);
    cobj.fixed("energy_kcal", ranked[ci].energy_kcal, 6);
    cobj.fixed("rel_energy_kcal", rel_energies[ci], 6);
    cobj.fixed("boltzmann_weight", weights[ci], 10);
    cobj.str("force_field", force_field);

    cobj.key("atoms");
    out.push_back('[');
    for (unsigned ai = 0; ai < mol.getNumAtoms(); ++ai) {
      if (ai > 0) out.push_back(',');
      const RDKit::Atom *atom = mol.getAtomWithIdx(ai);
      const auto &p = conf.getAtomPos(ai);
      JsonObj aobj(out);
      aobj.num("index", ai);
      aobj.num("atomic_num", atom->getAtomicNum());
      aobj.str("symbol", atom->getSymbol());
      aobj.fixed("x", std::isfinite(p.x) ? p.x : 0.0, 6);
      aobj.fixed("y", std::isfinite(p.y) ? p.y : 0.0, 6);
      aobj.fixed("z", std::isfinite(p.z) ? p.z : 0.0, 6);
      aobj.close();
    }
    out.push_back(']');

    cobj.key("bonds");
    out.push_back('[');
    bool first_bond = true;
    for (const auto bond : mol.bonds()) {
      if (!first_bond) out.push_back(',');
      first_bond = false;
      JsonObj bobj(out);
      bobj.num("begin_idx", bond->getBeginAtomIdx());
      bobj.num("end_idx", bond->getEndAtomIdx());
      bobj.num("order", bond_order_3d(bond));
      bobj.close();
    }
    out.push_back(']');
    cobj.close();
  }
  out.push_back(']');
  top.close();
  return out;
}

// Runs `body` and converts every failure into (status, *out_err) without ever unwinding.
template <typename Fn>
int32_t guarded(char **out_err, Fn &&body) noexcept {
  try {
    quiet_rdkit_logs();
    body();
    return CHEM_BRIDGE_OK;
  } catch (const BridgeError &e) {
    set_err(out_err, e.what());
    return e.status;
  } catch (const RDKit::MolSanitizeException &e) {
    set_err_prefixed(out_err, "sanitization: ", e.what());
    return CHEM_BRIDGE_ERR_CHEMISTRY;
  } catch (const RDKit::FileParseException &e) {
    set_err_prefixed(out_err, "parse: ", e.what());
    return CHEM_BRIDGE_ERR_PARSE;
  } catch (const std::bad_alloc &) {
    set_err(out_err, "out of memory");
    return CHEM_BRIDGE_ERR_INTERNAL;
  } catch (const std::exception &e) {
    set_err_prefixed(out_err, "internal: ", e.what());
    return CHEM_BRIDGE_ERR_INTERNAL;
  } catch (...) {
    set_err(out_err, "internal: unknown C++ exception");
    return CHEM_BRIDGE_ERR_INTERNAL;
  }
}

int32_t emit_json(char **out_json, char **out_err, const std::string &json) noexcept {
  *out_json = dup_cstr(json);
  if (*out_json == nullptr) {
    set_err(out_err, "out of memory");
    return CHEM_BRIDGE_ERR_INTERNAL;
  }
  return CHEM_BRIDGE_OK;
}

bool init_outs(char **out_json, char **out_err) noexcept {
  if (out_err != nullptr) *out_err = nullptr;
  if (out_json == nullptr) {
    set_err(out_err, "out_json must not be NULL");
    return false;
  }
  *out_json = nullptr;
  return true;
}

}  // namespace

// ===========================================================================
// Exported C ABI

extern "C" {

CHEM_BRIDGE_API uint32_t chem_bridge_abi_version(void) { return CHEM_BRIDGE_ABI_VERSION; }

CHEM_BRIDGE_API const char *chem_bridge_rdkit_version(void) { return CHEM_BRIDGE_RDKIT_VERSION; }

CHEM_BRIDGE_API void chem_bridge_free_string(char *ptr) { std::free(ptr); }

CHEM_BRIDGE_API void chem_bridge_free_buffer(uint8_t *ptr) { std::free(ptr); }

CHEM_BRIDGE_API int32_t chem_bridge_build_info_json(char **out_json, char **out_err) {
  if (!init_outs(out_json, out_err)) return CHEM_BRIDGE_ERR_INVALID_ARGUMENT;
  std::string json;
  const int32_t st = guarded(out_err, [&] {
    JsonObj o(json);
    o.num("abi", CHEM_BRIDGE_ABI_VERSION);
    o.str("rdkit", RDKit::rdkitVersion);
    o.str("rdkit_pinned", CHEM_BRIDGE_RDKIT_VERSION);
    o.raw("components", CHEM_BRIDGE_COMPONENTS_JSON);
    o.num("boost_version_macro", BOOST_VERSION);
#if defined(_MSC_VER)
    o.str("compiler", "msvc " + std::to_string(_MSC_FULL_VER));
#elif defined(__clang__)
    o.str("compiler", std::string("clang ") + __clang_version__);
#elif defined(__GNUC__)
    o.str("compiler", std::string("gcc ") + __VERSION__);
#else
    o.str("compiler", "unknown");
#endif
    o.boolean("coordgen", true);
    o.boolean("inchi", true);
    o.boolean("proprietary_cdx_support", false);
    o.close();
  });
  if (st != CHEM_BRIDGE_OK) return st;
  return emit_json(out_json, out_err, json);
}

CHEM_BRIDGE_API int32_t chem_bridge_from_smiles_json(const char *smiles, char **out_json,
                                                     char **out_err) {
  if (!init_outs(out_json, out_err)) return CHEM_BRIDGE_ERR_INVALID_ARGUMENT;
  std::string json;
  const int32_t st = guarded(out_err, [&] {
    auto mol = parse_smiles(smiles);
    const InchiResult pre_inchi = compute_inchi(*mol);
    const LayoutEngine engine = coordgen_layout(*mol);
    rewedge(*mol);
    json = molecule_json(*mol, layout_of(engine), &pre_inchi);
  });
  if (st != CHEM_BRIDGE_OK) return st;
  return emit_json(out_json, out_err, json);
}

CHEM_BRIDGE_API int32_t chem_bridge_clean_2d_molblock(const char *molblock, char **out_json,
                                                      char **out_err) {
  if (!init_outs(out_json, out_err)) return CHEM_BRIDGE_ERR_INVALID_ARGUMENT;
  std::string json;
  const int32_t st = guarded(out_err, [&] {
    auto mol = parse_molblock(molblock);
    // Stereo has already been perceived from the input wedges/coordinates by the
    // parser and lives in the chiral tags / bond stereo; only geometry is replaced.
    const InchiResult pre_inchi = compute_inchi(*mol);
    const LayoutEngine engine = coordgen_layout(*mol);
    rewedge(*mol);
    json = molecule_json(*mol, layout_of(engine), &pre_inchi);
  });
  if (st != CHEM_BRIDGE_OK) return st;
  return emit_json(out_json, out_err, json);
}

CHEM_BRIDGE_API int32_t chem_bridge_mol_properties_from_molblock(const char *molblock,
                                                                 char **out_json,
                                                                 char **out_err) {
  if (!init_outs(out_json, out_err)) return CHEM_BRIDGE_ERR_INVALID_ARGUMENT;
  std::string json;
  const int32_t st = guarded(out_err, [&] {
    auto mol = parse_molblock(molblock);
    if (mol->getNumConformers() == 0) {
      throw BridgeError(CHEM_BRIDGE_ERR_PARSE, "molblock has no coordinates");
    }
    json = molecule_json(*mol, Layout::Input);
  });
  if (st != CHEM_BRIDGE_OK) return st;
  return emit_json(out_json, out_err, json);
}

CHEM_BRIDGE_API int32_t chem_bridge_smiles_coords_f32(const char *smiles, uint8_t **out_buf,
                                                      size_t *out_len, char **out_err) {
  if (out_err != nullptr) *out_err = nullptr;
  if (out_buf == nullptr || out_len == nullptr) {
    set_err(out_err, "out_buf and out_len must not be NULL");
    return CHEM_BRIDGE_ERR_INVALID_ARGUMENT;
  }
  *out_buf = nullptr;
  *out_len = 0;
  return guarded(out_err, [&] {
    auto mol = parse_smiles(smiles);
    (void)coordgen_layout(*mol);
    const auto &conf = mol->getConformer();
    const size_t n = mol->getNumAtoms();
    const size_t bytes = n * 2 * sizeof(float);
    auto *buf = static_cast<uint8_t *>(std::malloc(bytes == 0 ? 1 : bytes));
    if (buf == nullptr) throw std::bad_alloc();
    for (size_t i = 0; i < n; ++i) {
      const auto &p = conf.getAtomPos(static_cast<unsigned>(i));
      const float xy[2] = {static_cast<float>(p.x), static_cast<float>(p.y)};
      // Little-endian on every supported target (arm64, x86-64).
      std::memcpy(buf + i * 2 * sizeof(float), xy, sizeof(xy));
    }
    *out_buf = buf;
    *out_len = bytes;
  });
}

CHEM_BRIDGE_API int32_t chem_bridge_embed_conformers_json(const char *smiles, int max_confs,
                                                          int random_seed, int use_mmff94s,
                                                          char **out_json, char **out_err) {
  if (!init_outs(out_json, out_err)) return CHEM_BRIDGE_ERR_INVALID_ARGUMENT;
  if (max_confs <= 0) {
    set_err(out_err, "max_confs must be at least 1");
    return CHEM_BRIDGE_ERR_INVALID_ARGUMENT;
  }
  std::string json;
  const int32_t st = guarded(out_err, [&] {
    auto work_mol = parse_smiles(smiles);
    if (work_mol->getNumAtoms() == 0) {
      throw BridgeError(CHEM_BRIDGE_ERR_PARSE, "molecule has no atoms");
    }
    if (work_mol->getNumAtoms() > kMaxConformerAtoms) {
      throw BridgeError(CHEM_BRIDGE_ERR_INVALID_ARGUMENT,
                        "molecule exceeds 600-atom limit for 3D conformer embedding");
    }
    const unsigned int target_confs = static_cast<unsigned int>(std::min(max_confs, 256));
    std::string force_field;
    std::string method;
    std::vector<RankedConformer> ranked;

    {
      // Serialize RDKit embedding, force-field setup, and post-minimization RMSD
      // deduplication (symmetrizeTerminalAtoms + SubstructMatch) because RDKit mutates
      // unsynchronized globals (ControlCHandler, LogStateSetter, static SmartsParserParams),
      // and restore the host process's SIGINT handler on scope exit.
      RdkitGlobalGuard global_guard;

      RDKit::MolOps::addHs(*work_mol);
      if (work_mol->getNumAtoms() > kMaxConformerAtoms) {
        throw BridgeError(
            CHEM_BRIDGE_ERR_INVALID_ARGUMENT,
            "molecule with explicit hydrogens exceeds 600-atom limit for 3D conformer embedding");
      }

      if (work_mol->getNumAtoms() == 1) {
        auto *conf = new RDKit::Conformer(1);
        conf->set3D(true);
        conf->setAtomPos(0, RDGeom::Point3D(0.0, 0.0, 0.0));
        work_mol->addConformer(conf, true);
      } else {
        RDKit::DGeomHelpers::EmbedParameters params = RDKit::DGeomHelpers::ETKDGv3;
        // RDKit computes per-conformer seeds as `(ci + 1) * params.randomSeed` when
        // `enableSequentialRandomSeeds` is false; `randomSeed == 0` collapses every
        // conformer to seed 0 (1 unique conformer). Normalize non-positive seeds to
        // strictly positive deterministic defaults while keeping overflow-safe folding.
        params.randomSeed =
            random_seed > 0 ? random_seed : (random_seed == 0 ? 0x517cc1b7 : 1);
        params.numThreads = 1;
        params.pruneRmsThresh = 0.35;
        params.clearConfs = true;
        params.enforceChirality = true;

        RDKit::INT_VECT conf_ids;
        RDKit::DGeomHelpers::EmbedMultipleConfs(*work_mol, conf_ids, target_confs, params);
        if (conf_ids.empty()) {
          params.useRandomCoords = true;
          params.ignoreSmoothingFailures = true;
          RDKit::DGeomHelpers::EmbedMultipleConfs(*work_mol, conf_ids, target_confs, params);
        }
        if (conf_ids.empty() || work_mol->getNumConformers() == 0) {
          throw BridgeError(CHEM_BRIDGE_ERR_CHEMISTRY, "ETKDGv3 failed to embed any conformer");
        }
      }

      std::vector<std::pair<int, double>> ff_res;

      if (work_mol->getNumAtoms() == 1) {
        ff_res.emplace_back(0, 0.0);
        force_field = use_mmff94s != 0 ? "mmff94s" : "mmff94";
        method = use_mmff94s != 0 ? "etkdgv3_mmff94s" : "etkdgv3_mmff94";
      } else {
        // RDKit's MMFFMolProperties checks `mmffVariant == "MMFF94s"` (case-sensitive lowercase `s`).
        const std::string mmff_variant = use_mmff94s != 0 ? "MMFF94s" : "MMFF94";
        RDKit::MMFF::MMFFOptimizeMoleculeConfs(*work_mol, ff_res, /*numThreads=*/1,
                                               /*maxIters=*/1000, mmff_variant);
        const bool mmff_ok =
            !ff_res.empty() && ff_res.size() == work_mol->getNumConformers() &&
            std::all_of(ff_res.begin(), ff_res.end(), [](const std::pair<int, double> &p) {
              return p.first != -1 && std::isfinite(p.second);
            });
        if (mmff_ok) {
          force_field = use_mmff94s != 0 ? "mmff94s" : "mmff94";
          method = use_mmff94s != 0 ? "etkdgv3_mmff94s" : "etkdgv3_mmff94";
        } else {
          ff_res.clear();
          const auto uff_types = RDKit::UFF::getAtomTypes(*work_mol);
          bool uff_ok = false;
          if (uff_types.second) {
            RDKit::UFF::UFFOptimizeMoleculeConfs(*work_mol, ff_res, /*numThreads=*/1,
                                                 /*maxIters=*/1000);
            uff_ok =
                !ff_res.empty() && ff_res.size() == work_mol->getNumConformers() &&
                std::all_of(ff_res.begin(), ff_res.end(), [](const std::pair<int, double> &p) {
                  return p.first != -1 && std::isfinite(p.second);
                });
          }
          if (uff_ok) {
            force_field = "uff";
            method = "etkdgv3_uff";
          } else {
            ff_res.assign(work_mol->getNumConformers(), std::make_pair(0, 0.0));
            force_field = "etkdgv3_unoptimized";
            method = "etkdgv3_unoptimized";
          }
        }
      }

      ranked.reserve(work_mol->getNumConformers());
      size_t idx = 0;
      for (auto cit = work_mol->beginConformers(); cit != work_mol->endConformers();
           ++cit, ++idx) {
        const RDKit::Conformer *conf = cit->get();
        bool all_finite = true;
        for (unsigned ai = 0; ai < work_mol->getNumAtoms(); ++ai) {
          const auto &p = conf->getAtomPos(ai);
          if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) {
            all_finite = false;
            break;
          }
        }
        if (!all_finite) continue;
        const double e = idx < ff_res.size() && std::isfinite(ff_res[idx].second)
                             ? ff_res[idx].second
                             : 0.0;
        ranked.push_back(RankedConformer{conf, e, idx});
      }
      if (ranked.empty()) {
        throw BridgeError(CHEM_BRIDGE_ERR_INTERNAL, "no finite 3D conformers produced");
      }

      std::sort(ranked.begin(), ranked.end(),
                [](const RankedConformer &a, const RankedConformer &b) {
                  if (a.energy_kcal != b.energy_kcal) return a.energy_kcal < b.energy_kcal;
                  return a.original_idx < b.original_idx;
                });

      // Post-minimization heavy-atom aligned RMSD deduplication (proper rotation only, det=+1)
      // so conformers that relax into the same minimum do not inflate Boltzmann populations.
      ranked = deduplicate_conformers_post_min(*work_mol, ranked, kPostMinRmsdThresh);
      if (ranked.size() > target_confs) {
        ranked.resize(target_confs);
      }
    }

    json = conformer_ensemble_json(*work_mol, ranked, method, force_field);
  });
  if (st != CHEM_BRIDGE_OK) return st;
  return emit_json(out_json, out_err, json);
}

}  // extern "C"
