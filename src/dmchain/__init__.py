"""dmchain: modular, self-contained DFT -> loss function -> charge yield -> CCDarkSens limits chain, one command per material.

A material is described by one YAML spec (specs/<material>.yaml). The chain runs stages, each cached in a workspace with a hash of the
spec sections it depends on (changing a setting reruns that stage and everything downstream; unchanged stages are skipped):

    structure  -> structure.json            (atoms, cell volume/mass, density; from a builder, a CIF or ase bulk())
    relax      -> structure_relaxed.json    (optional: dftkit.autorelax, several functionals, symmetry/rattle checks; MPI)
    validate   -> validation.json           (optional: SOC gaps with PBE / r2SCAN / TB09 / HSE06 vs experiment; MPI)
    response   -> response.npz              (ground state, gap, scissor, RPA eps/ELF at all irreducible q; GPAW, MPI)
    package    -> <material>_<tag>.mrp.h5   (dmtargets material response package: direction-averaged ELF + metadata, eta -> 0)
    large_q    -> <..>_lq.mrp.h5            (impulse-approximation tail to 50 1/A with semicore levels; default on)
    ionization -> ionization_table*.csv     (P(n_e|E) from the material's own DOS, cascade MC + uncertainty variants; default on)
    ccdarksens -> rates/, material card, scan config fragment (CCDarkSens inputs via the 'elf' backend)
    limits     -> limits.json, limits.png   (CCDarkSens C++ profile-likelihood limits per analysis/mediator/yield variant; default on)

`profile: new_material` in a spec switches on what a material without earlier work needs (relaxation, multi-functional gaps, scissor
to the best computed gap when no measured gap is given); explicit spec keys always win. Defaults are in dmchain.spec.DEFAULTS.

Each stage is a plain function in dmchain.stages registered in STAGES; alternative implementations (another DFT code, a k.p response,
QCDark2, a different functional) are added as new stage methods selected in the spec, without touching the other stages, because the
only contract between stages is the file each one writes.
CLI:  python -m dmchain run specs/Si.yaml [--only response,package] [--force package]    python -m dmchain status specs/Si.yaml
"""
