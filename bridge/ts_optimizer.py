"""Transition-state solvers used by the PySCF bridge."""
import os


def optimize_ts(gradient, threshold, *, numerical=False):
    solver = os.environ.get("TS_OPTIMIZER", "geometric")
    print("TS optimizer:", solver)
    if solver == "geometric":
        from pyscf.geomopt.geometric_solver import kernel

        # PySCF supplies the initial Hessian except for epc, where geomeTRIC
        # differentiates gradients at the starting geometry.
        converged, mol = kernel(gradient, transition=True, convergence_gmax=threshold,
                                hessian="first" if numerical else True)
    elif solver == "qsdopt":
        from pyscf.qsdopt.qsd_optimizer import QSD

        optimizer = QSD(gradient, stationary_point="TS")
        optimizer.kernel(gthres=threshold)
        converged, mol = optimizer.converged, optimizer.mol
    else:
        raise ValueError("TS_OPTIMIZER must be geometric or qsdopt")
    if not converged:
        raise RuntimeError(f"{solver} transition-state search did not converge")
    return mol
