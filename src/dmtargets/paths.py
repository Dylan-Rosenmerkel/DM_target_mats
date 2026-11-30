"""Machine-specific locations, in one place (see INSTALL.md).

Every location used by the scripts comes from an environment variable, with a default that works on a fresh machine after
`bash scripts/install.sh`. The shell side is scripts/env.sh (same names, same defaults); a per-machine override file
`local_env.sh` at the repository root (git-ignored) is read by scripts/env.sh, and can be `source`d before running Python too.

    DMT_REPO          repository root                                   (default: this checkout)
    DMT_WORK          scratch / run directories (large, not in git)     (default: ~/work)
    DMT_OPT           installed programs (QE, Yambo, ROOT env, ...)     (default: ~/opt)
    QE_BIN            Quantum ESPRESSO 7.3.1 bin/                       (default: $DMT_OPT/qe/bin)
    QE_XC_BIN         QE built with libxc (meta-GGAs)                    (default: $DMT_OPT/qe_xc/bin)
    WANNIER90_X       wannier90.x                                       (default: $DMT_OPT/wannier90/wannier90.x)
    YAMBO_BIN         Yambo 5.2.4 bin/                                  (default: $DMT_OPT/yambo_src/yambo-5.2.4-sio/bin)
    GPAW_SETUP_PATH   GPAW PAW setups                                   (default: $DMT_OPT/gpaw-setups)
    GPAW_SL_SITE      GPAW built with ScaLAPACK (PYTHONPATH entry)      (default: $DMT_OPT/gpaw_sl/site)
    MAMBA_ROOT        micromamba root (envs: ccd = ROOT, mlip)          (default: $DMT_OPT/mamba)
    CCD               patched + built CCDarkSens source tree            (default: $DMT_WORK/ccd_build/src)
    ROOTPY            python of the ROOT env                            (default: $MAMBA_ROOT/root/envs/ccd/bin/python)
    CCDARKSENS_ROOT   CCDarkSens tree used for its data tables          (default: $CCD)
    QCDARK2_DIR       QCDark2 checkout (cross-checks only)              (default: $DMT_WORK/ext/qcdark2)
    DMT_MPIRUN        MPI launcher                                      (default: mpirun; + --allow-run-as-root as root, Open MPI)

Scripts written before 2026-11-30 used literal '~/work/...' and '~/opt/...' paths; `expand()` maps those prefixes onto DMT_WORK
and DMT_OPT, so the same strings work on any machine.
"""
import os

REPO = os.path.abspath(os.environ.get('DMT_REPO') or os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))


def _env(name, default):
    v = os.environ.get(name)
    return os.path.abspath(os.path.expanduser(v)) if v else default


WORK = _env('DMT_WORK', os.path.expanduser('~/work'))
OPT = _env('DMT_OPT', os.path.expanduser('~/opt'))
QE_BIN = _env('QE_BIN', os.path.join(OPT, 'qe', 'bin'))
QE_XC_BIN = _env('QE_XC_BIN', os.path.join(OPT, 'qe_xc', 'bin'))
WANNIER90_X = _env('WANNIER90_X', os.path.join(OPT, 'wannier90', 'wannier90.x'))
YAMBO_BIN = _env('YAMBO_BIN', os.path.join(OPT, 'yambo_src', 'yambo-5.2.4-sio', 'bin'))
GPAW_SETUP_PATH = _env('GPAW_SETUP_PATH', os.path.join(OPT, 'gpaw-setups'))
GPAW_SL_SITE = _env('GPAW_SL_SITE', os.path.join(OPT, 'gpaw_sl', 'site'))
MAMBA_ROOT = _env('MAMBA_ROOT', os.path.join(OPT, 'mamba'))
CCD = _env('CCD', os.path.join(WORK, 'ccd_build', 'src'))
ROOTPY = _env('ROOTPY', os.path.join(MAMBA_ROOT, 'root', 'envs', 'ccd', 'bin', 'python'))
CCDARKSENS_ROOT = _env('CCDARKSENS_ROOT', CCD)
QCDARK2_DIR = _env('QCDARK2_DIR', os.path.join(WORK, 'ext', 'qcdark2'))


def _mpirun():
    """MPI launcher: $DMT_MPIRUN, else mpirun (+ --allow-run-as-root when running as root under Open MPI, which refuses root)."""
    v = os.environ.get('DMT_MPIRUN')
    if v:
        return v
    if hasattr(os, 'geteuid') and os.geteuid() == 0:
        import shutil, subprocess
        exe = shutil.which('mpirun')
        try:
            if exe and 'Open MPI' in subprocess.run([exe, '--version'], capture_output=True, text=True, timeout=20).stdout:
                return 'mpirun --allow-run-as-root'
        except Exception:                        # noqa: BLE001
            pass
    return 'mpirun'


MPIRUN = _mpirun()
P100K = _env('P100K', os.path.join(CCDARKSENS_ROOT, 'data', 'p100K_table.csv'))


def expand(p):
    """Path string -> absolute path on this machine: '~/work/...' -> $DMT_WORK/..., '~/opt/...' -> $DMT_OPT/..., '$VAR' expanded,
    other '~' -> home. Use instead of os.path.expanduser for anything under ~/work or ~/opt."""
    if p is None:
        return p
    p = os.path.expandvars(str(p))
    for prefix, base in (('~/work', WORK), ('~/opt', OPT)):
        if p == prefix or p.startswith(prefix + '/'):
            return base + p[len(prefix):]
    return os.path.expanduser(p)


def work(*parts):
    """$DMT_WORK/<parts>, created if missing (directory part only)."""
    p = os.path.join(WORK, *parts)
    os.makedirs(p if not os.path.splitext(p)[1] else os.path.dirname(p), exist_ok=True)
    return p


def summary():
    return {k: v for k, v in globals().items() if k.isupper() and k != 'MPIRUN'}


if __name__ == '__main__':
    for k, v in summary().items():
        print(f'{k:16s} {v}  {"" if os.path.exists(v) else "(missing)"}')
