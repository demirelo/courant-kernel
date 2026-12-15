"""Check the native grid solves, pinned component probes and timing inputs."""

import argparse
import ctypes as ct
from fractions import Fraction
import json
import math
from pathlib import Path
import struct
from tempfile import TemporaryDirectory

import numpy as np

import fixtures
import native
import reference


FIELD_TOL = 1e-11
MEAN_TOL = 1e-12
RANGE_TOL = 1e-11
RATIONAL_TOL = 1e-12
MINIMUM_ORDER = 1.3
PROVIDERS = ("generated", "guarded", "raw")


def config(d,n,b):
    cfg = native.config(d,n,b)
    nu, speed = Fraction(1,64), abs(Fraction(b)) + Fraction(1,4)
    rate = d*(3*speed*n+2*nu*n*n)
    steps = math.ceil(Fraction(1,16)*rate/Fraction(9,10))
    native.require((cfg.d,cfg.n,cfg.steps,cfg.dt,cfg.viscosity,cfg.speed_bound) ==
                   (d,n,steps,fixtures.TIME/steps,float(nu),float(speed)), "Incorrect fixed schedule")
    return cfg


def exact_bound(cfg):
    dt,nu,speed = map(Fraction,(cfg.dt,cfg.viscosity,cfg.speed_bound))
    value = cfg.d*dt*(3*speed*cfg.n+2*nu*cfg.n**2)
    native.require(dt >= 0 and nu > 0 and speed >= 0 and 0 <= value <= 1, "Stored step violates the exact bound")
    return [value.numerator,value.denominator]


def max_gap(a,b):
    delta = np.subtract(a,b)
    np.abs(delta,out=delta)
    return float(delta.max())


def same_bits(a,b):
    return np.array_equal(a.view(np.uint64),b.view(np.uint64))


def plain_solve(lib, provider, cfg, initial, *, sentinel=np.nan, observer=None):
    out,stats = np.full_like(initial,sentinel),native.Stats()
    initial_id = native.field_sha256(initial)
    solve = getattr(lib,native.PROVIDERS[provider])
    observer = native.Observer() if observer is None else observer
    status = solve(ct.byref(cfg),native.pointer(initial),native.pointer(out),ct.byref(stats),observer,None)
    native.require(initial_id == native.field_sha256(initial), f"{provider} modified its initial field")
    return status,out,stats


def verify_work(stats,cfg):
    native.require((stats.steps,stats.rhs_evaluations,stats.time) == (cfg.steps,2*cfg.steps,cfg.dt*cfg.steps),
                   "Observed work or time differs from the fixed schedule")
    native.require(stats.boundary_mass == stats.first_stage_flux == stats.second_stage_flux == 0,
                   "The periodic solver reported physical boundary flux")


def translated_views(n, shift):
    """Pair the wrapped destination blocks with the matching oracle views."""
    from itertools import product

    slices = []
    for distance in reversed(shift):
        j = distance % n
        if j:
            slices.append(((slice(0,j),slice(n-j,n)),(slice(j,n),slice(0,n-j))))
        else:
            slices.append(((slice(None),slice(None)),))
    return [(tuple(a for a,_ in k),tuple(b for _,b in k)) for k in product(*slices)]


def execute(lib, provider, cfg, initial, oracle, *, shift=None, strict_sign=0, allow_raw_failure=False):
    exact_bound(cfg)
    shape = (cfg.n,)*cfg.d
    native.require(initial.shape == shape and initial.dtype == np.float64 and initial.flags.c_contiguous,
                   "Expected a contiguous x-fast binary64 grid")
    lo,hi = float(initial.min()),float(initial.max())
    native.require(math.isfinite(lo) and math.isfinite(hi) and max(abs(lo),abs(hi)) <= cfg.speed_bound,
                   "Initial field violates the finite speed bound")
    section_pairs = None if shift is None else translated_views(cfg.n,shift)
    sentinel = -0.8125
    out,stats = np.full_like(initial,sentinel),native.Stats()
    initial_id,mean = native.field_sha256(initial),float(initial.mean())
    phases = {phase:{"count":0,"max_mean_drift":0.0,"max_range_excess":0.0,"max_reference_field_gap":0.0}
              for phase in (1,2,3)}
    zero_count,last_zero = [0]*cfg.d,[0]*cfg.d
    min_signed,max_signed,max_ratio = math.inf,0.0,0.0
    frames,endpoint,first_nonfinite = 0,None,None
    identities = []
    errors = []

    @native.StageObserver
    def observe(step,phase,data,cells,_context):
        nonlocal frames,endpoint,first_nonfinite,last_zero,min_signed,max_signed,max_ratio
        try:
            ordinal = (0,0) if frames == 0 else ((frames-1)//3+1,(frames-1)%3+1)
            native.require((step,phase) == ordinal and cells == initial.size and bool(data), "Incorrect stage observation")
            frames += 1
            q = np.ctypeslib.as_array(data,(cells,)).reshape(shape)
            lower,upper = float(q.min()),float(q.max())
            if not (math.isfinite(lower) and math.isfinite(upper)):
                native.require(allow_raw_failure and provider == "raw", f"{provider} returned a nonfinite stage")
                if first_nonfinite is None:
                    native.require(phase in (1,2) and any(last_zero) and bool(np.isnan(q).any()),
                                   "The raw nonfinite phase lacks a preceding zero-speed pair with a NaN")
                    first_nonfinite = {"step":step,"phase":phase,"preceding_zero_pairs_by_axis":last_zero,
                                       "nan_cells":int(np.count_nonzero(np.isnan(q)))}
                return 0
            native.require(first_nonfinite is None, "Raw stage became finite after a NaN")
            if strict_sign:
                minimum,maximum = (lower,upper) if strict_sign > 0 else (-upper,-lower)
                # In this box all cells are multiples of 2^-54, and their
                # at-most-half-unit differences and halved slopes are exact.
                # Monotone rounding keeps each minmod trace inside the box.
                native.require(0.25 <= minimum <= maximum <= 0.75, "Cannot certify the sign of every minmod trace")
                min_signed,max_signed = min(min_signed,minimum),max(max_signed,maximum)
                max_ratio = max(max_ratio,maximum/minimum)
            elif phase in (0,1) or (phase == 3 and step < cfg.steps):
                last_zero = reference.zero_pairs(q)
                for axis,count in enumerate(last_zero):
                    zero_count[axis] += count
            if phase == 0:
                native.require(native.field_sha256(q) == initial_id, "The observed initial field differs")
                return 0
            row = phases[phase]
            row["count"] += 1
            row["max_mean_drift"] = max(row["max_mean_drift"],abs(float(q.mean())-mean))
            row["max_range_excess"] = max(row["max_range_excess"],lo-lower,upper-hi)
            expected = oracle[step-1,phase-1]
            difference = max_gap(q,expected) if section_pairs is None else max(max_gap(q[a],expected[b]) for a,b in section_pairs)
            row["max_reference_field_gap"] = max(row["max_reference_field_gap"],difference)
            if allow_raw_failure or not strict_sign:
                identities.append(native.field_sha256(q))
            if phase == 3 and step == cfg.steps:
                endpoint = native.field_sha256(q)
            return 0
        except Exception as error:
            errors.append(error)
            return 1

    solve = getattr(lib,native.OBSERVED_PROVIDERS[provider])
    status = solve(ct.byref(cfg),native.pointer(initial),native.pointer(out),ct.byref(stats),observe,None)
    if errors:
        raise errors[0]
    verify_work(stats,cfg)
    native.require(frames == 1+3*cfg.steps and native.field_sha256(initial) == initial_id, "Missing frames or changed input")
    plain_status,plain_field,plain_stats = plain_solve(lib,provider,cfg,initial,sentinel=sentinel)
    verify_work(plain_stats,cfg)
    native.require(plain_status == status and same_bits(out,plain_field), "Plain and observed outcomes differ in binary64")
    drift,excess,gap = (max(r[k] for r in phases.values()) for k in
                        ("max_mean_drift","max_range_excess","max_reference_field_gap"))
    native.require(drift <= MEAN_TOL and excess <= RANGE_TOL and gap <= FIELD_TOL,
                   f"{provider} failed independent field or invariant checks: {phases}")
    field_id = native.field_sha256(out)
    unchanged = bool(np.all(out == sentinel))
    if first_nonfinite is not None:
        native.require(status == 4 and unchanged, "The raw zero-speed failure did not roll back")
    else:
        native.require(status == 0 and endpoint == field_id, "Native solve did not return the observed endpoint")
    result = {"status":status,"initial_sha256":initial_id,"final_sha256":field_id if status == 0 else None,
              "plain_sha256":native.field_sha256(plain_field) if status == 0 else None,"plain_observed_bits_match":True,
              "rollback_output_unchanged":unchanged if status != 0 else None,"first_nonfinite":first_nonfinite,
              "steps":stats.steps,"rhs_evaluations":stats.rhs_evaluations,"observed_frames":frames,
              "max_mean_drift":drift,"max_range_excess":excess,"max_reference_field_gap":gap,
              "zero_pair_faces_by_axis":zero_count,"phase_checks":phases,
              "min_signed_cell":min_signed if strict_sign else None,"max_signed_cell":max_signed if strict_sign else None,
              "min_signed_trace":min_signed if strict_sign else None,
              "max_signed_stage_ratio":max_ratio if strict_sign else None}
    return result,out,identities


def methods(lib, initial, cfg, oracle, *, providers=PROVIDERS, shift=None, strict_sign=0, allow_raw_failure=False):
    rows,fields,phases = {},{},{}
    for provider in providers:
        rows[provider],fields[provider],phases[provider] = execute(
            lib,provider,cfg,initial,oracle,shift=shift,strict_sign=strict_sign,allow_raw_failure=allow_raw_failure)
    gaps = {name:max_gap(fields["generated"],field) for name,field in fields.items()
            if name != "generated" and rows[name]["status"] == 0}
    if "guarded" in rows and "raw" in rows and rows["raw"]["status"] == 0:
        native.require(same_bits(fields["guarded"],fields["raw"]) and phases["guarded"] == phases["raw"],
                       "Guard changed field bits on an eligible nonzero-speed solve")
        gaps["raw_vs_guarded"] = max_gap(fields["guarded"],fields["raw"])
    native.require(max(gaps.values(),default=0.0) <= FIELD_TOL, "Provider endpoints disagree")
    return {"d":cfg.d,"n":cfg.n,"dt":cfg.dt,"steps":cfg.steps,"time":cfg.dt*cfg.steps,"viscosity":cfg.viscosity,
            "speed_bound":cfg.speed_bound,"step_bound":exact_bound(cfg),"providers":rows,"max_final_gaps":gaps},fields


def signed_values(d,n):
    powers = (3,9,13)
    return {i:Fraction((sum(powers[axis]*k for axis,k in enumerate(i)) + 5*i[0]*i[1] + 1) % 23 - 11, 16)
            for i in reference.points(d,n)}


def rational_inputs():
    regular_dt,regular_nu = Fraction(1,128),Fraction(1,64)
    for d in (2,3):
        for n in (1,2,3,5):
            for name,value in (("zero",0),("positive_constant",Fraction(1,4)),("negative_constant",Fraction(-1,4))):
                yield name,d,n,regular_dt,regular_nu,Fraction(3,4),{i:Fraction(value) for i in reference.points(d,n)}
        for n in (2,3,5):
            yield "signed",d,n,regular_dt,regular_nu,Fraction(3,4),signed_values(d,n)
        n = 5
        patch = {i:Fraction(1,2) if i in ((1,)*d,(2,)+(1,)*(d-1)) else Fraction(0) for i in reference.points(d,n)}
        yield "patch",d,n,regular_dt,regular_nu,Fraction(1,2),patch
        n = 2
        nu,m = Fraction(1,16),Fraction(1,4)
        yield "bound",d,n,Fraction(1,2*d),nu,m,{i:m*(-1)**sum(i) for i in reference.points(d,n)}
        yield "pure_averaging",d,n,Fraction(8,d),regular_nu,Fraction(0),{i:Fraction(0) for i in reference.points(d,n)}


def rational_cases(lib):
    rows = []
    for name,d,n,exact_dt,nu,speed,q in rational_inputs():
        dt = float(exact_dt)
        cfg = native.Config(d,n,1,dt,float(nu),float(speed))
        checked = exact_bound(cfg)
        if name in ("bound","pure_averaging"):
            native.require(exact_dt*d*(3*speed*n+2*nu*n*n) == 1 and (checked == [1,1]) == (d == 2),
                           "Equality case lacks the intended exact or best stored bound")
            if d == 3:
                native.require(Fraction(dt) < exact_dt < Fraction(math.nextafter(dt,math.inf)),
                               "Expected binary64 neighbors to bracket the exact 3D bound")
        states,slopes,zeros = reference.rational_step(q,d,n,Fraction(dt),nu)
        original_sum = sum(q.values())
        for state in states:
            native.require(sum(state.values()) == original_sum and min(q.values()) <= min(state.values())
                           and max(state.values()) <= max(q.values()), "Rational solution violates a physical invariant")
            if name in ("zero","positive_constant","negative_constant","pure_averaging"):
                native.require(state == q,"The rational constant changed")
        if n <= 2:
            native.require(not any(map(any,slopes)), "Repeated cells have a rational slope")
        if name == "patch":
            native.require(all(zeros[0]),"The localized patch did not expose zero pairs along every axis")
        expected = np.array([[reference.rational_field(x,d,n) for x in states]])
        source = reference.rational_field(q,d,n)
        row,_ = methods(lib,source,cfg,expected,allow_raw_failure=True)
        native.require(max(r["max_reference_field_gap"] for r in row["providers"].values()) <= RATIONAL_TOL,
                       "Rational fixture differs from a native stage")
        if name in ("zero","patch","pure_averaging"):
            native.require(row["providers"]["raw"]["status"] == 4,"Pinned zero pair did not reproduce a raw failure")
        mutations = {}
        if name == "signed" and n == 5:
            native.require(all(slopes[0]), "Signed witness has an inactive axis")
            for axis in range(d):
                for label in ("axis","seam","flux_sign","viscosity_sign","viscosity_factor","dx_power","slope"):
                    wrong,_,_ = reference.rational_step(q,d,n,Fraction(dt),nu,(label,axis))
                    mutations[f"{label}_{'xyz'[axis]}"] = max(max_gap(reference.rational_field(x,d,n),good)
                                                               for x,good in zip(wrong,expected[0],strict=True))
            native.require(min(mutations.values()) > 1e-4,"A mutated directional stencil escaped detection")
        rows.append({**row,"name":name,"exact_dt":[exact_dt.numerator,exact_dt.denominator],
                     "initial_rational":[[x.numerator,x.denominator] for x in map(Fraction,source.ravel())],
                     "nonzero_slopes_by_axis":list(slopes),"zero_pair_faces_by_axis":list(zeros),
                     "oracle_sha256":[native.field_sha256(x) for x in expected[0]],"mutations":mutations})
    return rows


def fp_bits(value):
    return struct.pack("<d",value).hex()


def close_component(value,expected):
    return math.isfinite(value) and abs(value-expected) <= max(4*math.ulp(expected), 2e-14*abs(expected))


def checked_probe(lib, d, n, axis, q, i, name):
    nu = fixtures.VISCOSITY
    source = reference.rational_field(q,d,n)
    index = int(np.ravel_multi_index(i[::-1],source.shape))
    expected,zero = reference.probe_values(q,d,n,axis,i,Fraction(nu))
    computed = {provider:native.probe(lib,provider,d,n,nu,axis,source,index) for provider in PROVIDERS}
    split_bits = {}
    summary = {}
    for provider,row in computed.items():
        native.require(row["parameter_valid"], f"{provider} rejected positive viscosity")
        summary[provider] = {"parameter_valid":True}
        for key,answer in expected.items():
            value = row[key]
            if key == "gradient":
                native.require(len(value) == d and all(close_component(x,float(y)) for x,y in zip(value,answer)),
                               f"{d}D {provider} {name} axis {axis} has incorrect normal or transverse gradient: {value}, want {answer}")
                summary[provider][key] = list(value)
            elif key in ("minus","plus") and zero and provider == "raw":
                native.require(math.isnan(value), "The pinned raw calculation did not expose its zero denominator")
                summary[provider][key] = "NaN"
            else:
                native.require(close_component(value,float(answer)), f"{d}D {provider} {name} axis {axis} {key}: {value}, want {answer}")
                summary[provider][key] = value
        split_bits[provider] = [fp_bits(row[k]) if math.isfinite(row[k]) else "NaN" for k in ("minus","plus")]
    match = split_bits["raw"] == split_bits["guarded"]
    native.require(match == (not zero), "Public guard changed a nonzero pair")
    return {"d":d,"n":n,"axis":axis,"cell":index,"xyz":list(i),"name":name,"raw_zero_pair_nan":zero,
            "nonzero_pair_bits_match":match if not zero else None,"split_bits":split_bits,"providers":summary,
            "expected":{k:[float(x) for x in v] if k == "gradient" else float(v) for k,v in expected.items()}}


def public_probes(lib):
    rows,validators = [],[]
    for d in (2,3):
        n = 4
        nu = fixtures.VISCOSITY
        signed = signed_values(d,n)
        source = reference.rational_field(signed,d,n)
        for axis in range(d):
            for provider in PROVIDERS:
                valid = [native.probe(lib,provider,d,n,x,axis,source,0)["parameter_valid"] for x in (-nu,0.0,nu)]
                native.require(valid == [False,False,True], "The component did not validate positive viscosity")
                validators.append({"d":d,"axis":axis,"provider":provider,"viscosities":[-nu,0.0,nu],"valid":valid})
            for i in signed:
                name = "seam" if i[axis] == n-1 else "interior"
                rows.append(checked_probe(lib,d,n,axis,signed,i,name))
            i = (0,)*d
            rows.append(checked_probe(lib,d,n,axis,{k:Fraction(0) for k in signed},i,"both_zero"))
            for stem,magnitude in (("subnormal",Fraction(math.ulp(0.0))),("tiny",Fraction(1e-300))):
                for direction in (-1,1):
                    q = {k:direction*magnitude*(-1)**k[axis] for k in signed}
                    rows.append(checked_probe(lib,d,n,axis,q,i,f"{stem}_{'negative' if direction < 0 else 'positive'}"))
            # The nonsymmetric array makes all transversely different components
            # nonzero somewhere, so an omitted transverse gradient cannot pass.
            for component in range(d):
                native.require(any(r["expected"]["gradient"][component] != 0 for r in rows
                                   if (r["d"],r["axis"]) == (d,axis) and r["name"] in ("interior","seam")),
                               "Gradient probes lack a nonzero component witness")
    return {"parameter_valid":validators,"cases":rows}


def rollback_checks(lib):
    rows = []
    sentinel = -0.8125

    @native.Observer
    def abort(step,_current,_stage,_stats,_context):
        return int(step > 0)

    for d in (2,3):
        n = 2
        nu = 1/16
        field = np.full((n,)*d,0.25)
        bad = field.copy()
        bad.flat[-1] = np.nan
        step = math.nextafter(float(Fraction(1,2*d)),math.inf)
        config_ok = native.Config(d,n,1,1/128,nu,1/4)
        cases = (("one_ulp_above_bound",native.Config(d,n,1,step,nu,1/4),field,2,None),
                 ("invalid_viscosity",native.Config(d,n,1,1/128,0.0,1/4),field,1,None),
                 ("invalid_speed_bound",native.Config(d,n,1,1/128,nu,1/8),field,1,None),
                 ("nonfinite_input",config_ok,bad,4,None),
                 ("observer_abort",config_ok,field,5,abort))
        for name,cfg,data,wanted,observer in cases:
            for provider in PROVIDERS:
                status,out,stats = plain_solve(lib,provider,cfg,data,sentinel=sentinel,observer=observer)
                unchanged = bool(np.all(out == sentinel))
                native.require(status == wanted and unchanged, f"{provider} failed {name} rollback: {status}")
                rows.append({"d":d,"n":n,"name":name,"provider":provider,"status":status,"output_unchanged":unchanged,
                             "input_sha256":native.field_sha256(data),"steps":stats.steps,"rhs_evaluations":stats.rhs_evaluations})
    return rows


def convergence(cases):
    rows,failures = [],[]
    for d,grids in fixtures.GRIDS.items():
        for fixture in (*"xyz"[:d],"diagonal"):
            for name in fixtures.BACKGROUNDS:
                group = [c for c in cases if (c["d"],c["fixture"],c["name"]) == (d,fixture,name)]
                native.require(tuple(c["n"] for c in group) == grids,"Analytic convergence coverage differs from the plan")
                for provider in PROVIDERS:
                    active = [c for c in group if c["providers"][provider]["status"] == 0]
                    missing = [c["n"] for c in group if c["providers"][provider]["status"] != 0]
                    errors = [c["mean_absolute_errors"][provider] for c in active]
                    orders = [math.log2(a/b) if a > 0 and b > 0 else None for a,b in zip(errors,errors[1:])]
                    row = {"d":d,"fixture":fixture,"name":name,"provider":provider,
                           "grids":[c["n"] for c in active],"unavailable_grids":missing,"errors":errors,"orders":orders}
                    if missing and name == "zero" and provider == "raw":
                        rows.append({**row,"decreasing":None,"passed":None})
                        continue
                    decreasing = not missing and all(a > b > 0 for a,b in zip(errors,errors[1:]))
                    passed = decreasing and orders[-1] >= MINIMUM_ORDER
                    rows.append({**row,"decreasing":decreasing,"passed":passed})
                    if not passed:
                        failures.append(f"{d}D {fixture} {name} {provider} convergence")
    return rows,failures


def run_suite(lib):
    probes = public_probes(lib)
    exact_rows = rational_cases(lib)
    rollback = rollback_checks(lib)
    cases,continuous = [],[]
    for d,grids in fixtures.GRIDS.items():
        for fixture in (*"xyz"[:d],"diagonal"):
            for name,b in fixtures.BACKGROUNDS.items():
                samples = [(0.0,0.125),(fixtures.TIME,0.375),(fixtures.TIME,0.8125)]
                continuous.append({"d":d,"fixture":fixture,"name":name,"b":b,
                                   "samples":[{"t":t,"phase_coordinate":z,"abs_residual_bound":fixtures.pde_residual(fixture,d,b,t,z)}
                                              for t,z in samples]})
                for n in grids:
                    cfg = config(d,n,b)
                    initial,initial_checks = fixtures.analytic(fixture,d,n,b,0.0)
                    analytic,final_checks = fixtures.analytic(fixture,d,n,b,fixtures.TIME)
                    analytic_mean = float(analytic.mean())
                    native.require(max(abs(analytic_mean-b),abs(float(initial.mean())-b)) <= MEAN_TOL,
                                   "Cell averages do not preserve the declared background")
                    oracle = reference.trajectory(initial,cfg.steps,cfg.dt,cfg.viscosity)
                    row,fields = methods(lib,initial,cfg,oracle,strict_sign=b,allow_raw_failure=(b == 0))
                    cases.append({**row,"fixture":fixture,"name":name,"b":b,"initial_range":[float(initial.min()),float(initial.max())],
                                  "initial_analytic":initial_checks,"final_analytic":final_checks,
                                  "analytic_sha256":native.field_sha256(analytic),"analytic_mean":analytic_mean,
                                  "mean_absolute_errors":{provider:float(np.mean(abs(field-analytic)))
                                                           for provider,field in fields.items()
                                                           if row["providers"][provider]["status"] == 0}})
    rates,failures = convergence(cases)
    observations = [row for case in (*cases,*exact_rows) for row in case["providers"].values()]
    return {"passed":not failures,"gate_failures":failures,"field_tolerance":FIELD_TOL,"mean_tolerance":MEAN_TOL,
            "range_tolerance":RANGE_TOL,"rational_tolerance":RATIONAL_TOL,"minimum_order":MINIMUM_ORDER,
            "case_count":len(cases),"rational_case_count":len(exact_rows),"observed_solve_count":len(observations),
            "observed_frame_count":sum(row["observed_frames"] for row in observations),"cases":cases,
            "rational_cases":exact_rows,"public_probes":probes,"rollback":rollback,"convergence":rates,
            "continuous_pde_checks":continuous}


def preflight_timing(lib):
    rows,inputs = [],set()
    for d,grids in fixtures.TIMING_GRIDS.items():
        for n in grids:
            for name in fixtures.TIMING_NAMES:
                b = fixtures.BACKGROUNDS[name]
                cfg = config(d,n,b)
                initial = fixtures.timing_initial(name,d,n,0)
                oracle = reference.trajectory(initial,cfg.steps,cfg.dt,cfg.viscosity)
                baseline = None
                for variant in fixtures.VARIANTS:
                    shift = fixtures.timing_shift(variant,d)
                    data = fixtures.timing_initial(name,d,n,variant)
                    input_id = native.field_sha256(data)
                    native.require(input_id not in inputs and same_bits(data,fixtures.translate(initial,shift)),
                                   "Preflight input is not a unique periodic translation")
                    inputs.add(input_id)
                    common,fields = methods(lib,data,cfg,oracle,providers=("generated","raw"),shift=shift,strict_sign=b)
                    if baseline is None:
                        native.require(variant == 0,"Translation zero must run first")
                        baseline = fields
                    hashes = {provider:native.field_sha256(field) for provider,field in fields.items()}
                    base_hash = {provider:native.field_sha256(field) for provider,field in baseline.items()}
                    undone = {provider:fixtures.undo_translation(field,variant) for provider,field in fields.items()}
                    undone_hash = {provider:native.field_sha256(field) for provider,field in undone.items()}
                    gaps = {provider:max_gap(field,baseline[provider]) for provider,field in undone.items()}
                    native.require(max(gaps.values()) <= FIELD_TOL,"Inverse translation disagrees with the baseline")
                    rows.append({"d":d,"n":n,"name":name,"b":b,"variant":variant,"shift":list(shift),"provider":"raw",
                                 "dt":cfg.dt,"time":cfg.steps*cfg.dt,"viscosity":cfg.viscosity,"speed_bound":cfg.speed_bound,
                                 "steps":cfg.steps,"rhs_evaluations":2*cfg.steps,"observed_frames":1+3*cfg.steps,
                                 "initial_sha256":input_id,"ck_sha256":hashes["generated"],"public_sha256":hashes["raw"],
                                 "baseline_ck_sha256":base_hash["generated"],"baseline_public_sha256":base_hash["raw"],
                                 "undo_ck_sha256":undone_hash["generated"],"undo_public_sha256":undone_hash["raw"],
                                 "max_generated_translation_gap":gaps["generated"],"max_public_translation_gap":gaps["raw"],
                                 "max_gap":common["max_final_gaps"]["raw"],
                                 **{f"{prefix}_{metric}":common["providers"][provider][metric]
                                    for prefix,provider in (("generated","generated"),("public","raw"))
                                    for metric in ("max_mean_drift","max_range_excess","max_reference_field_gap","min_signed_cell",
                                                   "max_signed_cell","min_signed_trace","max_signed_stage_ratio")}})
    native.require(len(inputs) == len(rows) == 200,"Incomplete set of translated input comparisons")
    return rows


def write_json(path,data):
    with path.open("x") as evidence:
        json.dump(data,evidence,indent=2,allow_nan=False)
        evidence.write("\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    image = parser.add_mutually_exclusive_group()
    image.add_argument("--source",type=Path,help="Directory that holds both pinned C files")
    image.add_argument("--library",type=Path,help="Existing strict native library")
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--preflight",type=Path,help="Output for all 200 untimed comparisons")
    args = parser.parse_args(argv)
    with TemporaryDirectory(prefix="ck-viscous-grids-verify-") as build:
        if args.library is None:
            path,metadata = native.build(build,args.source)
        else:
            path,metadata = args.library,{"library_sha256":native.sha256(args.library)}
        lib = native.open_library(path)
        validation = {**run_suite(lib),"build":metadata}
        write_json(args.output,validation)
        if validation["passed"] and args.preflight is not None:
            write_json(args.preflight,preflight_timing(lib))
    print(f"{'PASS' if validation['passed'] else 'FAIL'}: {validation['case_count']} analytic cases, "
          f"{validation['rational_case_count']} rational cases, {validation['observed_frame_count']} observed frames")
    return int(not validation["passed"])


if __name__ == "__main__":
    raise SystemExit(main())
