"""Audit the optimized paired record. Optionally check the frozen native field."""
import argparse
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
CK="ck_euler_solve"
PIN="lanyon_euler_solve"


def require(ok,reason):
    if not ok:
        raise ValueError(reason)


def check(data,field=None):
    for name in ("euler.c","euler.h","probe.c","euler_pinned.inc","run.py"):
        path=(ROOT/"solver" if name in ("euler.c","euler.h") else HERE)/name
        require(hashlib.sha256(path.read_bytes()).hexdigest()==data["source_sha256"][name],name)
    if field is not None:
        require(hashlib.sha256(field.read_bytes()).hexdigest()==data["frozen_native_raw_sha256"],
                "frozen field changed")
    probe=data["public_component_probes"]
    require(probe["cases_per_axis"]==128 and probe["all_match_threshold"],"component probes")
    trial=data["paired_comparison"]
    require((trial["side"],trial["workers_requested"],trial["end_time"])==(800,8,.8),"workload")
    last=None
    ratios=[]
    for pair,order in zip(trial["pairs"],((CK,PIN),(PIN,CK)),strict=True):
        require(pair["first"]==order[0] and pair["matches_frozen_native"] is True,"order or field")
        require(pair["equal_step_policy_counts"] and pair["final_fields_within_gate"],"comparison")
        require(len(pair["max_conserved_diff"])==4 and
                all(0<=x<=5e-8 for x in [*pair["max_conserved_diff"],pair["max_pressure_diff"]]),
                "endpoint")
        for name in order:
            m=pair[name]
            start,end=(datetime.fromisoformat(m[k]) for k in ("start_utc","end_utc"))
            duration=m["seconds_native_call"]
            require((last is None or last<=start) and start<end and
                    abs((end-start).total_seconds()-duration)<.05 and duration>0,"clock")
            last=end
            require((m["steps"],m["workers"],m["retries"],m["flattened"])==(7591,8,0,0),"step policy")
            require(m["min_density"]>0 and m["min_pressure"]>0 and 0<m["max_stage_cfl"]<=.45,"admissibility")
            require(len(m["balance_residual"])==4 and all(abs(e)<1e-9 for e in m["balance_residual"]),
                    "conservation")
        ratio=pair[PIN]["seconds_native_call"]/pair[CK]["seconds_native_call"]
        require(math.isclose(pair["pinned_over_ck"],ratio,rel_tol=1e-12),"ratio")
        ratios.append(ratio)
    return ratios


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--field",type=Path)
    data=json.loads((HERE/"optimized-paired-m4-max.json").read_text())
    print("Adapted public components / CK",check(data,p.parse_args().field))
