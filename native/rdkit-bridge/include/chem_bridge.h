/*
 * chem_bridge.h - BondSmith libchem_rdkit pure C ABI (MIT).
 *
 * One self-contained shared library per target:
 *   macOS libchem_rdkit.dylib | Windows chem_rdkit.dll | Linux libchem_rdkit.so
 * wrapping pinned static RDKit + Schrodinger CoordGen + IUPAC InChI.
 *
 * Memory rules (zero cross-DLL frees):
 *   - Every char* / uint8_t* returned through an out-parameter is allocated INSIDE
 *     the library and MUST be released with chem_bridge_free_string() /
 *     chem_bridge_free_buffer() respectively. Never call free() on them yourself.
 *   - Out-parameters are always written: NULL on the path not taken.
 *   - Strings returned directly by value (chem_bridge_rdkit_version) are static.
 *
 * Errors: functions return a chem_bridge_status. On any non-zero status *out_err
 * holds a UTF-8 message (free it with chem_bridge_free_string) and the payload
 * out-parameter is NULL. No C++ exception ever crosses this boundary.
 *
 * Threading: all functions may be called concurrently. CoordGen, InChI, CIP labeling,
 * and 3D conformer embedding/deduplication calls are serialized internally to protect
 * non-reentrant libraries and RDKit global state (and preserve the host SIGINT handler).
 *
 * JSON schema of the molecule payload (ABI 1): see native/rdkit-bridge/README.md.
 */
#ifndef BONDSMITH_CHEM_BRIDGE_H
#define BONDSMITH_CHEM_BRIDGE_H

#include <stddef.h>
#include <stdint.h>

#if defined(_WIN32)
#  if defined(CHEM_BRIDGE_BUILDING)
#    define CHEM_BRIDGE_API __declspec(dllexport)
#  else
#    define CHEM_BRIDGE_API __declspec(dllimport)
#  endif
#else
#  define CHEM_BRIDGE_API __attribute__((visibility("default")))
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* Bumped on any breaking change to signatures or the JSON schema. */
#define CHEM_BRIDGE_ABI_VERSION 1u

typedef enum chem_bridge_status {
  CHEM_BRIDGE_OK = 0,
  CHEM_BRIDGE_ERR_INVALID_ARGUMENT = 1, /* NULL pointer, empty input, bad UTF-8 */
  CHEM_BRIDGE_ERR_PARSE = 2,            /* SMILES / molblock could not be parsed */
  CHEM_BRIDGE_ERR_CHEMISTRY = 3,        /* sanitization / valence / kekulization */
  CHEM_BRIDGE_ERR_INTERNAL = 4          /* any other failure (caught C++ exception) */
} chem_bridge_status;

/* ABI version compiled into the library (== CHEM_BRIDGE_ABI_VERSION of its header). */
CHEM_BRIDGE_API uint32_t chem_bridge_abi_version(void);

/* Static NUL-terminated RDKit version, e.g. "2026.03.6". Do NOT free. */
CHEM_BRIDGE_API const char *chem_bridge_rdkit_version(void);

/* JSON object with pinned component versions (rdkit, coordgen, maeparser, inchi,
 * boost, compiler, abi). Free *out_json with chem_bridge_free_string. */
CHEM_BRIDGE_API int32_t chem_bridge_build_info_json(char **out_json, char **out_err);

/* Release memory returned by this library. NULL is accepted and ignored. */
CHEM_BRIDGE_API void chem_bridge_free_string(char *ptr);
CHEM_BRIDGE_API void chem_bridge_free_buffer(uint8_t *ptr);

/* SMILES -> sanitize -> CoordGen 2D -> IUPAC 2013 CIP labels (new CIPLabeler) ->
 * wedges -> canonical SMILES, InChI 1.07, InChIKey, atom/bond tables, V3000 molblock. */
CHEM_BRIDGE_API int32_t chem_bridge_from_smiles_json(const char *smiles,
                                                     char **out_json,
                                                     char **out_err);

/* V2000/V3000 molblock -> CoordGen 2D clean-up. Atom order is preserved (explicit H
 * atoms are kept) so callers can map coordinates back onto their own scene graph.
 * Stereo perceived from the INPUT wedges/coordinates is preserved; wedges are
 * re-derived for the new coordinates. Same JSON schema as from_smiles. */
CHEM_BRIDGE_API int32_t chem_bridge_clean_2d_molblock(const char *molblock,
                                                      char **out_json,
                                                      char **out_err);

/* V2000/V3000 molblock -> properties (CIP, canonical SMILES, InChI, InChIKey, atom
 * composition) WITHOUT re-layout: coordinates and wedges are the input's.
 * Same JSON schema as from_smiles (with "layout":"input"). */
CHEM_BRIDGE_API int32_t chem_bridge_mol_properties_from_molblock(const char *molblock,
                                                                 char **out_json,
                                                                 char **out_err);

/* Fast path: SMILES -> CoordGen coordinates only, as a flat little-endian buffer of
 * 2*N float32 values [x0, y0, x1, y1, ...] in SMILES atom order.
 * *out_len receives the size in BYTES. Free *out_buf with chem_bridge_free_buffer. */
CHEM_BRIDGE_API int32_t chem_bridge_smiles_coords_f32(const char *smiles,
                                                      uint8_t **out_buf,
                                                      size_t *out_len,
                                                      char **out_err);

/* Additive optional symbol (ABI 1 backwards-compatible):
 * Embeds up to `max_confs` 3D conformers with RDKit ETKDGv3 (randomSeed, numThreads=1,
 * pruneRmsThresh=0.35), optimizes each conformer with MMFF94s/MMFF94 (falling back to
 * UFF when MMFF lacks atom parameters, e.g. boron/metals), deduplicates post-minimization
 * conformers by proper-rotation heavy-atom aligned RMSD, computes relative energies
 * (kcal/mol) and Boltzmann populations at 298.15 K, and writes compact JSON to *out_json.
 * Rejects molecules exceeding 600 atoms (including explicit hydrogens).
 * Non-positive `random_seed` values are normalized to a strictly positive deterministic
 * default so multi-conformer sampling never collapses to a single seed.
 * Free *out_json and *out_err with chem_bridge_free_string(). */
CHEM_BRIDGE_API int32_t chem_bridge_embed_conformers_json(const char *smiles,
                                                          int max_confs,
                                                          int random_seed,
                                                          int use_mmff94s,
                                                          char **out_json,
                                                          char **out_err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* BONDSMITH_CHEM_BRIDGE_H */
