"""OpenMM helpers for the deletion simulations: platform choice, model preparation
(PDBFixer) and one simulation run (Amber14 with GBn2 implicit solvent)."""

from __future__ import annotations

from pathlib import Path

from .utils import AA1_TO_3

def get_platform(name: str = "auto"):
    import openmm as mm
    names = ["CUDA", "OpenCL", "CPU"] if name in (None, "auto") else [name]
    for n in names:
        try:
            platform = mm.Platform.getPlatformByName(n)
            system = mm.System()
            system.addParticle(1.0)
            mm.Context(system, mm.VerletIntegrator(0.001), platform)
            return platform
        except Exception:  # noqa: BLE001 - platform not usable on this machine
            continue
    raise RuntimeError(f"No usable OpenMM platform among {names}")


def build_model(pdb_path: Path, mutation: tuple | None = None, ph: float = 7.0):
    """Clean structure with PDBFixer; mutation = (chain_id, resid, ref1, alt1)."""
    from pdbfixer import PDBFixer

    fixer = PDBFixer(filename=str(pdb_path))
    fixer.removeHeterogens(keepWater=False)
    if mutation:
        chain_id, resid, ref, alt = mutation
        fixer.applyMutations([f"{AA1_TO_3[ref].upper()}-{resid}-{AA1_TO_3[alt].upper()}"], chain_id)
    fixer.findMissingResidues()
    fixer.missingResidues = {}           # chains are already split at gaps; do not rebuild loops
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(ph)
    return fixer.topology, fixer.positions


def _forcefield():
    from openmm import app
    return app.ForceField("amber14-all.xml", "implicit/gbn2.xml")


CUTOFF_NM = {"value": 2.0}   # set from config.md.nonbonded_cutoff_nm in run_md


def _system(topology):
    from openmm import app, unit
    return _forcefield().createSystem(topology, nonbondedMethod=app.CutoffNonPeriodic,
                                      nonbondedCutoff=CUTOFF_NM["value"] * unit.nanometer,
                                      constraints=app.HBonds)


def simulate(topology, positions, out_dir: Path, mcfg: dict, seed: int, platform) -> tuple[Path, Path]:
    import openmm as mm
    from openmm import app, unit

    out_dir.mkdir(parents=True, exist_ok=True)
    temp = mcfg["temperature_k"] * unit.kelvin
    dt_fs = mcfg["timestep_fs"]
    integrator = mm.LangevinMiddleIntegrator(temp, 1.0 / unit.picosecond, dt_fs * unit.femtoseconds)
    integrator.setRandomNumberSeed(seed)
    sim = app.Simulation(topology, _system(topology), integrator, platform)
    sim.context.setPositions(positions)
    sim.minimizeEnergy(maxIterations=int(mcfg["minimize_max_iter"]))
    start_pdb = out_dir / "start.pdb"
    with open(start_pdb, "w") as fh:
        app.PDBFile.writeFile(topology, sim.context.getState(getPositions=True).getPositions(), fh, keepIds=True)
    sim.context.setVelocitiesToTemperature(temp, seed)
    steps_per_ns = int(round(1e6 / dt_fs))
    sim.step(max(1, int(mcfg["equilibration_ns"] * steps_per_ns)))
    frame_every = max(1, int(round(mcfg["frame_interval_ps"] * 1000 / dt_fs)))
    traj = out_dir / "traj.dcd"
    sim.reporters.append(app.DCDReporter(str(traj), frame_every))
    sim.reporters.append(app.StateDataReporter(str(out_dir / "log.csv"), frame_every, step=True,
                                               potentialEnergy=True, temperature=True, speed=True))
    sim.step(max(frame_every, int(mcfg["production_ns"] * steps_per_ns)))
    del sim
    return start_pdb, traj
