# AutoMate XT smoke fixtures

Four unmodified members of `parasolid.zip` from [Jones et al., AutoMate v1](https://doi.org/10.5281/zenodo.7776208), [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). The filenames below use one-based catalogue positions. SHA-256 digests cover the original, decompressed member bytes.

| File | Member under `parasolid/` | SHA-256 |
| --- | --- | --- |
| `171.x_t` | `0030754c6223a71f8ac5c8b2_165146bd96593c677f10711e_2db129b6815806d2652d5932_default_jjrei.x_t` | `c29694b5aec9442232c282b784cfa3c5b973e1e9ef6b63dfd16a2fbed384a4c3` |
| `220296.x_t` | `7510a482656ea5523d1d5f00_99514be2bf076b97f3235467_e27e3c604fdfef8de64cfed5_default_jjdeq.x_t` | `47e26f5786591da58c5abe977c2308006a37408b36bbc421e7b2754efe78a843` |
| `351211.x_t` | `c2fd9d799321c85cd2ed1f24_6f39c10447e36d9db5e6f7e5_caedbfe18b2af8c99fe6582b_default_jjeei.x_t` | `ec2449108dd6848055a9904e366ec9321a1a3c39467a100fae5de628be4a31dc` |
| `351224.x_t` | `c301b6e5add2f7323e979038_2d2a08f50f709659e6b503a2_0ef22430a015495551a6070a_default_jjiei.x_t` | `4396164080db4c19008e473f9c37f93d1db2ecfbcb7c1057730f912ccc3235f4` |

These cases cover chart trimming, parameter curves on two tori, a surface intersection and a closed surface without boundary edges. They test offline display and the separation between sampled edges and checked bodies. They do not measure coverage of the full dataset.

[wire-441.csv](wire-441.csv) lists the 441 wire-only previews from the original 1,622-member local XT audit. Each row pins the one-based position in the same AutoMate v1 archive and the ZIP CRC32 of the uncompressed member. Run `python tools/automate/audit.py --wire441` from the repository root to verify and replay those members. The command may fetch missing XT blocks. The renderer does not use the manifest to choose a meshing algorithm.
