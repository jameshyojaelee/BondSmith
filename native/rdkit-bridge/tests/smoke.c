/* Standalone C smoke test for libchem_rdkit (pure C99 caller, no RDKit headers).
 * Exits non-zero on the first failed check. Run via ctest or scripts/build.sh. */
#include "chem_bridge.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;

#define CHECK(cond, ...)                         \
  do {                                           \
    if (!(cond)) {                               \
      fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
      fprintf(stderr, __VA_ARGS__);              \
      fprintf(stderr, "\n");                     \
      ++failures;                                \
    }                                            \
  } while (0)

static void expect_contains(const char *json, const char *needle, const char *label) {
  CHECK(json != NULL && strstr(json, needle) != NULL, "%s: missing %s", label, needle);
}

static void smiles_case(const char *label, const char *smiles, const char *needles[], size_t n) {
  char *json = NULL;
  char *err = NULL;
  int32_t st = chem_bridge_from_smiles_json(smiles, &json, &err);
  CHECK(st == CHEM_BRIDGE_OK, "%s: status %d (%s)", label, (int)st, err ? err : "");
  CHECK(err == NULL, "%s: err must be NULL on success", label);
  for (size_t i = 0; i < n; ++i) expect_contains(json, needles[i], label);
  printf("ok   %-22s %.*s...\n", label, 90, json ? json : "(null)");
  chem_bridge_free_string(json);
  chem_bridge_free_string(err);
}

int main(void) {
  CHECK(chem_bridge_abi_version() == CHEM_BRIDGE_ABI_VERSION, "abi mismatch");
  const char *ver = chem_bridge_rdkit_version();
  CHECK(ver != NULL && strlen(ver) >= 7, "rdkit version");
  printf("libchem_rdkit abi=%u rdkit=%s\n", chem_bridge_abi_version(), ver ? ver : "?");

  char *info = NULL, *err = NULL;
  CHECK(chem_bridge_build_info_json(&info, &err) == CHEM_BRIDGE_OK, "build info");
  expect_contains(info, "\"coordgen\":\"3.0.2\"", "build info");
  expect_contains(info, "\"inchi\":\"1.07.3\"", "build info");
  expect_contains(info, "\"proprietary_cdx_support\":false", "build info");
  printf("info %s\n", info ? info : "(null)");
  chem_bridge_free_string(info);

  /* Expected identifiers are the published InChIKeys for these structures; the Rust
   * crate re-checks them (and masses) against PubChem-sourced fixtures. */
  const char *aspirin[] = {"\"inchikey\":\"BSYNRYMUTXBXSQ-UHFFFAOYSA-N\"", "\"layout\":\"coordgen\""};
  smiles_case("aspirin", "CC(=O)Oc1ccccc1C(=O)O", aspirin, 2);
  const char *s_ibu[] = {"\"cip\":\"S\""};
  smiles_case("(S)-ibuprofen", "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O", s_ibu, 1);
  const char *z_butene[] = {"\"cip\":\"Z\""};
  smiles_case("(Z)-2-butene", "C/C=C\\C", z_butene, 1);

  /* Error paths: parse error, NULL argument, and no leak of payload on failure. */
  char *json = (char *)0x1;
  err = NULL;
  int32_t st = chem_bridge_from_smiles_json("C1CC(", &json, &err);
  CHECK(st == CHEM_BRIDGE_ERR_PARSE, "bad SMILES status %d", (int)st);
  CHECK(json == NULL, "payload must be NULL on error");
  CHECK(err != NULL && strlen(err) > 0, "error message expected");
  printf("ok   bad SMILES -> %d (%s)\n", (int)st, err ? err : "");
  chem_bridge_free_string(err);

  err = NULL;
  st = chem_bridge_from_smiles_json(NULL, &json, &err);
  CHECK(st == CHEM_BRIDGE_ERR_INVALID_ARGUMENT, "NULL SMILES status %d", (int)st);
  chem_bridge_free_string(err);

  err = NULL;
  st = chem_bridge_from_smiles_json("C[N](C)(C)(C)(C)C", &json, &err);
  CHECK(st == CHEM_BRIDGE_ERR_CHEMISTRY || st == CHEM_BRIDGE_ERR_PARSE, "hypervalent N status %d", (int)st);
  printf("ok   hypervalent N -> %d (%s)\n", (int)st, err ? err : "");
  chem_bridge_free_string(err);

  /* Invalid UTF-8 rejected at the C ABI with CHEM_BRIDGE_ERR_INVALID_ARGUMENT. */
  err = NULL;
  st = chem_bridge_from_smiles_json("\xff\xfe\xfd", &json, &err);
  CHECK(st == CHEM_BRIDGE_ERR_INVALID_ARGUMENT, "bad UTF-8 SMILES status %d", (int)st);
  CHECK(json == NULL, "payload must be NULL on bad UTF-8");
  chem_bridge_free_string(err);

  const char *bad_utf8_mb =
      "bad\xff\xfeutf8\n"
      "     RDKit          2D\n"
      "\n"
      "  0  0  0  0  0  0  0  0  0  0999 V3000\n"
      "M  V30 BEGIN CTAB\n"
      "M  V30 COUNTS 1 0 0 0 0\n"
      "M  V30 BEGIN ATOM\n"
      "M  V30 1 C 0.0 0.0 0.0 0\n"
      "M  V30 END ATOM\n"
      "M  V30 END CTAB\n"
      "M  END\n";
  err = NULL;
  st = chem_bridge_mol_properties_from_molblock(bad_utf8_mb, &json, &err);
  CHECK(st == CHEM_BRIDGE_ERR_INVALID_ARGUMENT, "bad UTF-8 molblock status %d", (int)st);
  CHECK(json == NULL, "payload must be NULL on bad UTF-8 molblock");
  chem_bridge_free_string(err);

  /* Large V3000 coordinates (1e15 / -1e15) must not overflow signed 64-bit formatting. */
  const char *huge_coord_mb =
      "huge-coords\n"
      "     RDKit          2D\n"
      "\n"
      "  0  0  0  0  0  0  0  0  0  0999 V3000\n"
      "M  V30 BEGIN CTAB\n"
      "M  V30 COUNTS 1 0 0 0 0\n"
      "M  V30 BEGIN ATOM\n"
      "M  V30 1 C 1000000000000000.0 -1000000000000000.0 0.0 0\n"
      "M  V30 END ATOM\n"
      "M  V30 END CTAB\n"
      "M  END\n";
  json = NULL;
  err = NULL;
  st = chem_bridge_mol_properties_from_molblock(huge_coord_mb, &json, &err);
  CHECK(st == CHEM_BRIDGE_OK, "huge V3000 coord status %d (%s)", (int)st, err ? err : "");
  expect_contains(json, "\"x\":1000000000000000.000000", "huge V3000 x");
  expect_contains(json, "\"y\":-1000000000000000.000000", "huge V3000 y");
  chem_bridge_free_string(json);
  chem_bridge_free_string(err);

  /* Binary fast path. */
  uint8_t *buf = NULL;
  size_t len = 0;
  err = NULL;
  st = chem_bridge_smiles_coords_f32("c1ccccc1", &buf, &len, &err);
  CHECK(st == CHEM_BRIDGE_OK && len == 6 * 2 * sizeof(float), "coords_f32 len=%zu", len);
  chem_bridge_free_buffer(buf);
  chem_bridge_free_string(err);

  chem_bridge_free_string(NULL);
  chem_bridge_free_buffer(NULL);

  if (failures) {
    fprintf(stderr, "%d smoke check(s) failed\n", failures);
    return 1;
  }
  printf("all smoke checks passed\n");
  return 0;
}
