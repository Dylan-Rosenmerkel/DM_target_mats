# CCDarkSens integration

Drop-in pieces that let CCDarkSens (branch `ccdarksens` of this repository; upstream github.com/Diegocami97/CCDarkSens) compute
DM–electron rates from our DFT loss functions. Design and validation: `docs/theory/ccdarksens_integration.md`.

- `python/ccdarkphys/elf/`: new backend `elf` (copy into `<CCDarkSens>/python/ccdarkphys/`).
- `patches/0001-grid-generator-elf-backend.patch`: `git apply` in the CCDarkSens tree (adds `backend: "elf"` and `elf_h5`).
- `elf_generate_example.json`: example rate-grid config.
- `test_elf_backend.py`: regression test against `dmtargets.rates` (worst deviation 0.61 % on DarkELF's Si table).

The material input is a dmtargets material response package (`*.mrp.h5`), written by `python -m dmchain run specs/<material>.yaml`
(`src/dmchain/`) or by the adapters in `src/dmtargets/material_response.py`.
