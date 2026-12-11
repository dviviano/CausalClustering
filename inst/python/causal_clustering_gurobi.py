"""Solve the R package's sparse Gurobi model with the gurobipy interface."""

from time import monotonic

import gurobipy as gp
import numpy as np


def solve(data, params):
    started = monotonic()
    with gp.Env(params={"OutputFlag": 0}) as env, gp.Model(env=env) as model:
        x = model.addMVar(
            len(data["start"]),
            lb=np.asarray(data["lb"]),
            ub=np.asarray(data["ub"]),
            vtype=np.asarray(data["vtype"]),
        )
        model.addMConstr(data["A"], x, np.asarray(data["sense"]), np.asarray(data["rhs"]))
        # Gurobi requests writable sparse buffers; reticulate can share read-only R memory.
        model.setMObjective(data["Q"].copy(), None, 0.0, x, x, None, gp.GRB.MINIMIZE)
        x.Start = np.asarray(data["start"])
        for name, value in params.items():
            if name != "TimeLimit":
                model.setParam(name, value)
        if "TimeLimit" in params:
            remaining = params["TimeLimit"] - (monotonic() - started)
            if remaining <= 0:
                return {"status": "TIME_LIMIT"}
            model.Params.TimeLimit = remaining
        model.optimize()
        status_names = {getattr(gp.GRB.Status, name): name for name in dir(gp.GRB.Status)
                        if name.isupper()}
        result = {"status": status_names.get(model.Status, str(model.Status)),
                  "runtime": model.Runtime, "nodecount": model.NodeCount}
        # Bounds can be available after a time limit even without an incumbent.
        try:
            result["objbound"] = model.ObjBound
        except (AttributeError, gp.GurobiError):
            pass
        if model.SolCount:
            result.update(x=x.X, objval=model.ObjVal, mipgap=model.MIPGap)
        return result
