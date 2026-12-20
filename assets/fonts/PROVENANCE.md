# Font Provenance & License Audit (`assets/fonts/`)

All bundled fonts in BondSmith are strictly permissive (`OFL-1.1` / `Apache-2.0`) and metric-compatible with publication chemistry typography. **Zero LPPL, GUST Font License (including TeX Gyre Heros), GPL, or proprietary fonts are included.**

## Font Family Inventory

| Family | Role | Upstream Repository | Version / Ref | License (SPDX) | License File |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Arimo** | Primary metric-exact sans-serif for chemical atom/caption labels (ACS, RSC, Wiley, Nature) | `https://github.com/googlefonts/arimo` | `main` (`fonts/ttf/`) | `OFL-1.1` *(originally Apache-2.0; upstream relicensed to SIL OFL 1.1)* | `arimo/LICENSE.txt` |
| **Liberation Sans** | Fallback metric-exact sans-serif for Helvetica/Arial chemical compatibility | `https://github.com/liberationfonts/liberation-fonts` | `2.1.5` (`liberation-fonts-ttf-2.1.5.tar.gz`) | `OFL-1.1` | `liberation-sans/LICENSE.txt` |
| **STIX Two Text & Math** | Scientific/mathematical glyphs, Greek symbols ($\delta$, $\Xi$), reaction & spectroscopy notation | `https://github.com/stipub/stixfonts` | `v2.13b171` (`fonts/static_ttf/`) | `OFL-1.1` | `stix-two/LICENSE.txt` |
| **Inter** | Application UI chrome and 16:9 HD Slide Deck bold typography | `https://github.com/rsms/inter` | `v4.1` (`Inter-4.1.zip`) | `OFL-1.1` | `inter/LICENSE.txt` |
| **JetBrains Mono** | Monospace numeric readouts, ppm/Hz tables, SMILES/InChI, CLI/JSON inspection | `https://github.com/JetBrains/JetBrainsMono` | `v2.304` (`JetBrainsMono-2.304.zip`) | `OFL-1.1` | `jetbrains-mono/LICENSE.txt` |

## Upstream Download URLs

- **Arimo:** `https://raw.githubusercontent.com/googlefonts/arimo/main/fonts/ttf/Arimo-{Regular,Bold,Italic,BoldItalic}.ttf` and `.../OFL.txt`
- **Liberation Sans:** `https://github.com/liberationfonts/liberation-fonts/files/7261482/liberation-fonts-ttf-2.1.5.tar.gz`
- **STIX Two:** `https://raw.githubusercontent.com/stipub/stixfonts/v2.13b171/fonts/static_ttf/{STIXTwoText-{Regular,Bold,Italic,BoldItalic},STIXTwoMath-Regular}.ttf` and `.../OFL.txt`
- **Inter:** `https://github.com/rsms/inter/releases/download/v4.1/Inter-4.1.zip`
- **JetBrains Mono:** `https://github.com/JetBrains/JetBrainsMono/releases/download/v2.304/JetBrainsMono-2.304.zip`

## SHA-256 Checksums

```text
d7a8b187cf8444d4cfee102e8eae9e3043682fd5106d5d33ed677fe268a0e2ba  arimo/Arimo-Bold.ttf
77c967d49d4ef4a63c39fbcd1e27892102e503e35a20983cb058430c4f268b34  arimo/Arimo-BoldItalic.ttf
ffdf690e4357a392e4edcc3df0b3adb0302920f75e54f2e6eec355afbe7edcba  arimo/Arimo-Italic.ttf
41b22bc8f0b51f932825d37bc55b5eb6ba67dfe599a626e4aff2b43b624f9f8c  arimo/Arimo-Regular.ttf
c46fda6859efb80c0a3c1faa868908a3d2fcb26eb7fd9602d73bebeec21bca3a  arimo/LICENSE.txt
288316099b1e0a47a4716d159098005eef7c0066921f34e3200393dbdb01947f  inter/Inter-Bold.ttf
948405a16cdc62701da5f4005ed068ca5f4d27061d98f7974ccfc37831d9581d  inter/Inter-BoldItalic.ttf
bbc051dd204b5019a1aa0bc0ae2aa8a05ab13e7a3f979fa357631dc7feb6833a  inter/Inter-Italic.ttf
97ad806f526e41546d46365bb3a393145f75b7b1568913db74549ad8b8dba872  inter/Inter-Medium.ttf
40d692fce188e4471e2b3cba937be967878f631ad3ebbbdcd587687c7ebe0c82  inter/Inter-Regular.ttf
78a843fade9d4612a5567302fb595b56976eb5fcebf4fea5a5912d638bafcde3  inter/Inter-SemiBold.ttf
262481e844521b326f5ecd053e59b98c8b2da78c8ee1bdbb6e8174305e54935a  inter/LICENSE.txt
5590990c82e097397517f275f430af4546e1c45cff408bde4255dad142479dcb  jetbrains-mono/JetBrainsMono-Bold.ttf
9d0a1f7a708e6af183f1193b7e81d40da294f5c67682c085d8401c60aac8ded4  jetbrains-mono/JetBrainsMono-Italic.ttf
31c92d01a8a08528b718a43addf0ad3df0af2ca4b7b3290a452f70f358e14d3d  jetbrains-mono/JetBrainsMono-Medium.ttf
a0bf60ef0f83c5ed4d7a75d45838548b1f6873372dfac88f71804491898d138f  jetbrains-mono/JetBrainsMono-Regular.ttf
30f0c136e3c88e422d0791acd97238870f9054a9729bc34cf2ff0d4ed8cac4ad  jetbrains-mono/LICENSE.txt
93fed46019c38bbe566b479d22148e2e8a1e85ada614accb0211c37b2c61c19b  liberation-sans/LICENSE.txt
788abee4c806d660e8aee46689dd8540cd4bb98da03dcc9d171ce3efd99a9173  liberation-sans/LiberationSans-Bold.ttf
698da70fc191cc5f33ad4d6d3fe830fe4624b898ea2e3169955928b7c491f1ee  liberation-sans/LiberationSans-BoldItalic.ttf
e5bae5c4cde31f22142753855f4f8fb86da6ff39955ed3c0a11248b0d16948b0  liberation-sans/LiberationSans-Italic.ttf
76d04c18ea243f426b7de1f3ad208e927008f961dc5945e5aad352d0dfde8ee8  liberation-sans/LiberationSans-Regular.ttf
0c8825913b60d858aacdb33c4ca6660a7d64b0d6464702efbb19313f5765861a  stix-two/LICENSE.txt
49b22767985171bce579307b21d98f4d35012fa39e316acc4ffcab8644dfb69b  stix-two/STIXTwoMath-Regular.ttf
89adbb9907c40465e061f084598dbebd5a802e30c6e2d38612205b9c87281cae  stix-two/STIXTwoText-Bold.ttf
f11eced04bcd8919ad92ccc0251878be9a46fa45fa76c514e3abfbf605a3160f  stix-two/STIXTwoText-BoldItalic.ttf
5a0ed1c0c1d3d4f83f2d00bcd4a0a991a7b0755beacee0a57b26762327a84c22  stix-two/STIXTwoText-Italic.ttf
0566a1be411c0b2463fad8563b33f1c299442b8882c7fce9ef95e079f43233da  stix-two/STIXTwoText-Regular.ttf
```
