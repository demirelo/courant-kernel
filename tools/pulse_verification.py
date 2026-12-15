"""Independent fixtures and complete-step checks for a generated periodic pulse solver."""

from dataclasses import dataclass
from fractions import Fraction
import ctypes as ct
import hashlib
import math
import struct


FIELD_TOL = 1e-11
MEAN_TOL = 1e-12
RANGE_TOL = 1e-12
TV_TOL = 3e-13
PLAN_FIELDS = ("dx", "dt", "scale", "c", "predictor", "positive_speed", "negative_speed")
CONVERGENCE_GRIDS = (32, 64, 128, 256)
PDouble = ct.POINTER(ct.c_double)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def bits(value):
    return struct.unpack("<Q",struct.pack("<d",value))[0]


def decode(word):
    return struct.unpack("<d",struct.pack("<Q",word))[0]


def field_bits(field):
    return tuple(map(bits,field))


def field_bytes(field):
    return struct.pack(f"<{len(field)}d",*field)


def trace_bytes(states):
    return b"".join(struct.pack(f"<{len(state)}Q",*state) for state in states)


def read_trace(path,cells,frames):
    data = path.read_bytes()
    require(len(data)==8*cells*frames,f"Stored trace has the wrong byte count: {path.name}")
    return tuple(struct.iter_unpack(f"<{cells}Q",data))


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def tv(q):
    return math.fsum(abs(x-q[i-1]) for i,x in enumerate(q))


@dataclass(frozen=True)
class Case:
    name: str
    cells: int
    velocity: float
    final_time: float
    target_cfl: float
    initial: tuple[float,...]
    exact: tuple[float,...] | None = None

    def config(self):
        return self.cells,1.0,self.velocity,self.final_time,self.target_cfl

    def lean(self):
        return dict(n=self.cells,velocity=self.velocity,final_time=self.final_time,
                    target_cfl=self.target_cfl,initial=self.initial)


def pulse_averages(n,left,right,height,shift=Fraction(0)):
    width = Fraction(right)-Fraction(left)
    if width <= 0:
        width += 1
    left = (Fraction(left)+Fraction(shift)) % 1
    interval = (left,left+width)
    fields = []
    for i in range(n):
        low,high = Fraction(i,n),Fraction(i+1,n)
        length = sum(max(Fraction(0),min(high,interval[1]-period)-max(low,interval[0]-period)) for period in (0,1))
        fields.append(float(n*length*height))
    return tuple(fields)


def pulse_case(name,n,a,t,target,left=Fraction(1,4),right=Fraction(1,2),height=Fraction(1)):
    a,t,target = map(Fraction,(a,t,target))
    return Case(name,n,float(a),float(t),float(target),pulse_averages(n,left,right,height),
                pulse_averages(n,left,right,height,a*t))


def sine(n,a=0.0,t=0.0):
    h = math.pi/n
    return tuple((math.sin(h)/h)*math.sin(math.tau*((i+0.5)/n-a*t)) for i in range(n))


def cases():
    out = [pulse_case("deployment_positive",64,1,2,"9/10"),
           pulse_case("deployment_negative",64,-1,2,"9/10"),
           pulse_case("seam_crossing",17,"3/4","3/8","9/10",Fraction(3,4),Fraction(7,8)),
           pulse_case("seam_initial",17,"-3/4","1/8","9/10",Fraction(7,8),Fraction(1,8)),
           Case("zero_velocity",5,0.0,0.37,0.9,(0.5,-0.0,-0.5,0.25,0.0),(0.5,-0.0,-0.5,0.25,0.0)),
           Case("constant",3,-0.75,0.625,0.5,(-0.25,)*3,(-0.25,)*3),
           Case("nonsymmetric_3",3,0.75,0.625,0.5,(-0.375,0.625,0.125)),
           Case("nonsymmetric_5",5,-0.75,0.625,0.5,(-0.75,-0.25,0.125,0.625,0.375)),
           Case("limiter_ties",17,-0.5,0.375,0.75,
                (-0.5,-0.25,0.0,0.25,0.25,0.375,0.125,-0.125,-0.375,-0.625,0.0,0.0,0.5,0.25,-0.25,-0.0,-0.5))]
    for sign,label in ((1,"positive"),(-1,"negative")):
        a,t = sign*0.73,0.37
        for n in CONVERGENCE_GRIDS:
            out.append(Case(f"sine_{label}_{n}",n,a,t,0.9,sine(n),sine(n,a,t)))
    return tuple(out)


def independent_plan(case):
    n,_,a,t,target = case.config()
    require(type(n) is int and 3 <= n <= 2**53 and all(math.isfinite(x) for x in (a,t,target))
            and t > 0 and 0 < target < 1,"Invalid fixture configuration")
    dx = 1/n
    demand = ((abs(a)/dx)*t)/target
    require(math.isfinite(demand),"Requested plan has nonfinite step count")
    steps = max(1,math.ceil(demand))
    require(steps <= 2**53,"Requested plan has oversized step count")
    dt = t/steps
    scale = dt/dx
    c = abs(a)*scale
    if c > 1:
        require(steps < 2**53,"CFL correction would exceed exact step range")
        steps += 1
        dt = t/steps
        scale = dt/dx
        c = abs(a)*scale
    require(all(math.isfinite(x) and x > 0 for x in (dx,dt,scale)) and 0 <= c <= 1,"Invalid binary64 time plan")
    audit_a,audit_dt,audit_dx,audit_scale = map(Fraction,(abs(a),dt,dx,scale))
    require(audit_a*audit_dt <= audit_dx and audit_a*audit_scale <= 1,"Exact CFL of stored parameters exceeds 1")
    return {"steps":steps,**dict(zip(PLAN_FIELDS,map(bits,(dx,dt,scale,c,1-c,max(0.0,a),min(a,0.0))),strict=True))}


class Config(ct.Structure):
    _fields_ = [("cells",ct.c_size_t),*( (key,ct.c_double) for key in ("length","velocity","final_time","cfl"))]


class Info(ct.Structure):
    _fields_ = [("steps",ct.c_size_t),("dx",ct.c_double),("dt",ct.c_double)]


class PlanValues(ct.Structure):
    _fields_ = [("steps",ct.c_size_t),*((key,ct.c_double) for key in PLAN_FIELDS)]


class Wave1Prefix(ct.Structure):
    _fields_ = [("info",Info),("n",ct.c_size_t),*((key,ct.c_double) for key in
               ("velocity","positive_speed","negative_speed","scale","predictor"))]


def setup(lib):
    for name in ("ck_pulse_plan_create","ck_wave1_plan_create"):
        f = getattr(lib,name)
        f.argtypes,f.restype = [ct.POINTER(Config),ct.POINTER(ct.c_void_p)],ct.c_int
    for name in ("ck_wave1_step","ck_wave1_solve"):
        f = getattr(lib,name)
        f.argtypes,f.restype = [ct.c_void_p,PDouble,PDouble],ct.c_int
    lib.ck_wave1_plan_info.argtypes,lib.ck_wave1_plan_info.restype = [ct.c_void_p],Info
    lib.ck_wave1_plan_destroy.argtypes,lib.ck_wave1_plan_destroy.restype = [ct.c_void_p],None
    lib.ck_pulse_plan_eval.argtypes,lib.ck_pulse_plan_eval.restype = [ct.POINTER(Config),ct.POINTER(PlanValues)],ct.c_int
    return lib


def trace_native(lib,case,provider="generated",*,check_plan=True):
    if provider not in ("generated","wave1"):
        raise ValueError("Unknown native trace path")
    n = case.cells
    require(len(case.initial)==n,"Field length disagrees with the plan")
    cfg = Config(*case.config())
    p = ct.c_void_p()
    create = lib.ck_pulse_plan_create if provider == "generated" else lib.ck_wave1_plan_create
    require(create(ct.byref(cfg),ct.byref(p)) == 0 and p.value is not None,f"{provider} could not make plan")
    buffer = ct.c_double*n
    initial,q,out = buffer(*case.initial),buffer(*case.initial),buffer()
    start = field_bits(initial)
    states = [start]
    try:
        info = lib.ck_wave1_plan_info(p)
        live = ct.cast(p,ct.POINTER(Wave1Prefix)).contents
        require(live.n == n and bits(live.velocity) == bits(case.velocity),"Live wave1 plan layout or velocity differs")
        stored = {"steps":info.steps,"dx":bits(info.dx),"dt":bits(info.dt),"scale":bits(live.scale),
                  "c":bits(abs(case.velocity)*live.scale),"predictor":bits(live.predictor),
                  "positive_speed":bits(live.positive_speed),"negative_speed":bits(live.negative_speed)}
        if provider == "generated" and check_plan:
            values = PlanValues()
            require(lib.ck_pulse_plan_eval(ct.byref(cfg),ct.byref(values)) == 0,"Generated plan evaluation failed")
            observed = {"steps":values.steps,**{key:bits(getattr(values,key)) for key in PLAN_FIELDS}}
            require(observed == stored,"Generated plan evaluation differs from live plan")
            require(values.positive_speed == max(case.velocity,0.0) and values.negative_speed == min(case.velocity,0.0),
                    "Generated plan signed speeds differ")
        require(not check_plan or stored == independent_plan(case),f"{provider} plan disagrees with binary64 specification")
        for step in range(info.steps):
            require(lib.ck_wave1_step(p,q,q) == 0,f"{provider} failed step {step+1}")
            states.append(field_bits(q))
        require(lib.ck_wave1_solve(p,initial,out) == 0,"Full solve returned an error")
        require(field_bits(out) == states[-1] and field_bits(initial) == start,
                "Full solve differs from traced steps or overwrote input")
        return stored,tuple(states)
    finally:
        lib.ck_wave1_plan_destroy(p)


def conservative_step(q,a,scale):
    n = len(q)
    strength = 0.5*(1-abs(a)*scale)
    slopes = []
    for i,u in enumerate(q):
        jumps = (u-q[i-1],q[(i+1)%n]-u)
        slopes.append(sorted((0.0,*jumps))[1])
    if a >= 0:
        flux = [a*(u+strength*slope) for u,slope in zip(q,slopes,strict=True)]
    else:
        flux = [a*(q[(i+1)%n]-strength*slopes[(i+1)%n]) for i in range(n)]
    return [u-scale*(flux[i]-flux[i-1]) for i,u in enumerate(q)]


def trace_gap(case,plan,states):
    expected = list(case.initial)
    gap = 0.0
    scale = decode(plan["scale"])
    for encoded in states[1:]:
        expected = conservative_step(expected,case.velocity,scale)
        actual = list(map(decode,encoded))
        require(all(math.isfinite(x) for x in actual),"Nonfinite value in generated trace")
        gap = max(gap,max(abs(x-y) for x,y in zip(actual,expected,strict=True)))
    return gap


def compare_bits(expected,observed,label):
    require(len(expected) == len(observed),f"{label} trace record count differs")
    for step,(want,got) in enumerate(zip(expected,observed,strict=True)):
        require(len(want) == len(got),f"{label} step {step} field size differs")
        for i,(a,b) in enumerate(zip(want,got,strict=True)):
            require(a == b,f"{label} step {step} cell {i} differs in binary64 bits")


def check_case(case,generated,wave1,lean):
    want = independent_plan(case)
    plan,states = generated
    require(want == plan == wave1[0] == lean[0],"C, Lean and independent wave1 plans differ")
    require(len(states) == 1+want["steps"] and states[0] == field_bits(case.initial),"Trace omitted an expected field")
    compare_bits(states,wave1[1],"Native wave1")
    compare_bits(states,lean[1],"Lean Float")
    gap = trace_gap(case,plan,states)
    require(gap <= FIELD_TOL,f"Independent flux formulation disagrees by {gap}")
    n = case.cells
    first = case.initial
    lower,upper,mean = min(first),max(first),math.fsum(first)/n
    variation = tv(first)
    max_mean_drift,max_range_excess,max_tv_growth = 0.0,0.0,0.0
    for frame in states[1:]:
        q = tuple(map(decode,frame))
        max_mean_drift = max(max_mean_drift,abs(math.fsum(q)/n-mean))
        max_range_excess = max(max_range_excess,lower-min(q),max(q)-upper)
        now = tv(q)
        max_tv_growth = max(max_tv_growth,now-variation)
        variation = now
    require(max_mean_drift <= MEAN_TOL and max_range_excess <= RANGE_TOL and max_tv_growth <= TV_TOL,
            "Generated trace violated mean, range or periodic variation limits")
    if case.name.startswith("deployment_"):
        require(plan["steps"] == 143,"Deployment path must use 143 steps")
    a,dt,dx,scale = map(Fraction,(abs(case.velocity),decode(plan["dt"]),decode(plan["dx"]),decode(plan["scale"])))
    exact_space,exact_scale = a*dt/dx,a*scale
    final = tuple(map(decode,states[-1]))
    return {"name":case.name,"cells":n,"velocity":case.velocity,"final_time":case.final_time,"target_cfl":case.target_cfl,
            "plan_bits":plan,"max_field_gap":gap,"max_mean_drift":max_mean_drift,"max_range_excess":max_range_excess,
            "max_tv_growth":max_tv_growth,"initial_tv":tv(first),"final_tv":variation,"frames":len(states),
            "exact_stored_cfl_dt_over_dx":[exact_space.numerator,exact_space.denominator],
            "exact_stored_cfl_scale":[exact_scale.numerator,exact_scale.denominator],
            "wave1_bits_equal":True,"lean_float_bits_equal":True,"trace_sha256":sha256(trace_bytes(states)),
            "initial_sha256":sha256(field_bytes(first)),"final_sha256":sha256(field_bytes(final)),
            "mean_absolute_error":None if case.exact is None else math.fsum(abs(x-y) for x,y in zip(final,case.exact,strict=True))/n}


def convergence(rows):
    lookup = {row["name"]:row for row in rows}
    evidence = []
    for label in ("positive","negative"):
        errors = [lookup[f"sine_{label}_{n}"]["mean_absolute_error"] for n in CONVERGENCE_GRIDS]
        require(all(a > b > 0 for a,b in zip(errors,errors[1:])),f"{label} sine did not converge monotonically")
        orders = [math.log2(a/b) for a,b in zip(errors,errors[1:])]
        require(orders[-1] >= 1.5,f"{label} sine final order is below 1.5")
        evidence.append({"velocity":0.73 if label=="positive" else -0.73,"grids":list(CONVERGENCE_GRIDS),
                         "mean_absolute_errors":errors,"orders":orders})
    return evidence
