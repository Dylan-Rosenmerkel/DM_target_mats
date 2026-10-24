"""dmchain: modular, self-contained DFT -> loss function -> DM-rate input chain.

A material is described by one YAML spec (specs/<material>.yaml). The chain runs stages, each cached in a workspace with a hash of the
spec section it depends on (changing a setting reruns that stage and everything downstream; unchanged stages are skipped):

    structure  -> structure.json            (atoms, cell volume/mass, density)
    response   -> response.npz              (ground state, gap, scissor, RPA eps/ELF at all irreducible q; GPAW, MPI)
    package    -> <material>_<tag>.mrp.h5   (dmtargets material response package: direction-averaged ELF + metadata)
    ccdarksens -> rates/, ionization csv, scan config skeleton (CCDarkSens inputs via the 'elf' backend)

Each stage is a plain function in dmchain.stages registered in STAGES; alternative implementations (another DFT code, a k.p response,
QCDark2, a different functional) are added as new stage methods selected in the spec, without touching the other stages, because the
only contract between stages is the file each one writes.
CLI:  python -m dmchain run specs/Si.yaml [--only response,package] [--force package]    python -m dmchain status specs/Si.yaml
"""
