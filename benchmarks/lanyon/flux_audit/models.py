"""Independent flux formulas, data schemas and exact input domains."""
from dataclasses import dataclass
from fractions import Fraction
import hashlib
import re

from rational import Polynomial

XYZ = tuple("xyz")
MAGNETIC = tuple("B" + axis for axis in XYZ)
GEOMETRY = ("alpha",) + tuple("beta_" + axis for axis in XYZ)
HALF = Fraction(1, 2)
STANDARD_AXES = XYZ + ("vx", "vy", "vz")
SAMPLE_GENERATOR = "ck-flux-v2"


@dataclass(frozen=True)
class Model:
    kind: str
    prefix: str
    axes: tuple
    parameters: tuple
    state: tuple
    cleaning: bool = False
    relativistic: bool = False

    @property
    def fields(self):
        return {"coordinates": self.axes, "parameters": self.parameters,
                "state": self.state, "flux": tuple("flux_" + name for name in self.state)}

    @property
    def divisors(self):
        return tuple(name for name in ("rho", "m") if name in self.state + self.parameters)


def model_for(repository, variant):
    prefix = re.sub(r"_dg_p[12]$", "", variant)
    prefix = prefix.replace("viscous_burgers_isotropic_", "viscous_burgers_iso_")
    if repository == "ElectrostaticVlasov":
        match = re.fullmatch(r"es_vlasov_([1-3])x([1-3])v", prefix)
        if not match:
            raise ValueError(f"unsupported variant {variant}")
        x, v = map(int, match.groups())
        if x > v:
            raise ValueError(f"unsupported Vlasov dimensions {variant}")
        return Model("vlasov", prefix, XYZ[:x] + tuple("v" + a for a in XYZ[:v]),
                     ("q", "m"), ("f",) + tuple("E" + a for a in XYZ[:v]))

    family, sep, dimension = prefix.rpartition("_")
    if not sep or dimension not in ("1d", "2d", "3d"):
        raise ValueError(f"unsupported variant {variant}")
    axes = XYZ[:int(dimension[0])]
    if repository == "AdvectionDiffusion":
        parameters = ("a",) if len(axes) == 1 else tuple("a" + axis for axis in axes)
        extras = {"linear_advection": (), "advection_diffusion_iso": ("D",),
                  "advection_diffusion_full": tuple("D" + a + b for a in axes for b in axes)}
        if family in extras:
            return Model("advection", prefix, axes, parameters + extras[family], ("f",))
    if repository == "BurgersEquation":
        parameters = {"inviscid_burgers": (), "viscous_burgers_iso": ("nu",),
                      "viscous_burgers_full": tuple("nu_" + a + b for a in axes for b in axes)}
        if family in parameters:
            return Model("burgers", prefix, axes, parameters[family], ("f",))
    if repository == "CompressibleEuler" and family in ("compressible_euler", "isothermal_euler"):
        momentum = ("mom",) if len(axes) == 1 else tuple("mom" + axis for axis in axes)
        if family == "isothermal_euler":
            return Model("isothermal", prefix, axes, ("vt",), ("rho",) + momentum)
        return Model("euler", prefix, axes, ("gas_gamma",), ("rho",) + momentum + ("energy",))
    if repository == "IdealMHD" and family in ("ideal_mhd", "hyperbolic_ideal_mhd"):
        cleaning = family == "hyperbolic_ideal_mhd"
        state = ("rho",) + tuple("mom" + axis for axis in XYZ) + MAGNETIC + ("energy",)
        return Model("mhd", prefix, axes, ("gas_gamma", "chi") if cleaning else ("gas_gamma",),
                     state + (("psi",) if cleaning else ()), cleaning)

    if repository in ("MaxwellEquations", "GeneralRelativisticMaxwell"):
        relativistic = repository == "GeneralRelativisticMaxwell"
        local_family = family.removeprefix("gr_") if relativistic else family
        expected = ("gr_" if relativistic else "") + local_family
        if family == expected and local_family in ("maxwell", "hyperbolic_maxwell"):
            cleaning = local_family == "hyperbolic_maxwell"
            electric = tuple(("D" if relativistic else "E") + axis for axis in XYZ)
            return Model(
                "maxwell", prefix, axes, ("c", "chi", "gamma") if cleaning else ("c",),
                electric + MAGNETIC + (("phi", "psi") if cleaning else ())
                + (GEOMETRY if relativistic else ()), cleaning, relativistic,
            )
    raise ValueError(f"unsupported variant {repository}/{variant}")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return tuple(a[i] * b[j] - a[j] * b[i] for i, j in ((1, 2), (2, 0), (0, 1)))


def pressure(model, q):
    if model.kind == "isothermal":
        return q["rho"] * q["vt"] * q["vt"]
    momentum = tuple(q[name] for name in model.state if name.startswith("mom"))
    kinetic = HALF * dot(momentum, momentum) / q["rho"]
    field = tuple(q[name] for name in MAGNETIC) if model.kind == "mhd" else ()
    magnetic = HALF * dot(field, field)
    return (q["gas_gamma"] - 1) * (q["energy"] - kinetic - magnetic)


def fluid_flux(model, axis, q):
    j = XYZ.index(axis)
    names = tuple(name for name in model.state if name.startswith("mom"))
    velocity = tuple(q[name] / q["rho"] for name in names)
    field = tuple(q[name] for name in MAGNETIC) if model.kind == "mhd" else (0,) * len(names)
    total_pressure = pressure(model, q) + HALF * dot(field, field)
    flux = {"rho": q[names[j]]}
    for i, name in enumerate(names):
        flux[name] = q[name] * velocity[j] + (total_pressure if i == j else 0) - field[i] * field[j]
    if "energy" in q:
        flux["energy"] = (q["energy"] + total_pressure) * velocity[j] - field[j] * dot(velocity, field)
    if model.kind == "mhd":
        flux.update({name: velocity[j] * field[i] - field[j] * velocity[i]
                     for i, name in enumerate(MAGNETIC)})
    if model.cleaning:
        flux[MAGNETIC[j]] += q["psi"]
        flux["psi"] = q["chi"] * q["chi"] * field[j]
    return flux


def maxwell_flux(model, axis, q):
    j = XYZ.index(axis)
    normal = tuple(int(i == j) for i in range(3))
    d = tuple(q[name] for name in model.state[:3])
    b = tuple(q[name] for name in MAGNETIC)
    e, h = d, b
    if model.relativistic:
        shift = tuple(q[name] for name in GEOMETRY[1:])
        e = tuple(q["alpha"] * component + rotation
                  for component, rotation in zip(d, cross(shift, b), strict=True))
        h = tuple(q["alpha"] * component - rotation
                  for component, rotation in zip(b, cross(shift, d), strict=True))
    c2 = q["c"] * q["c"]
    d_normal = q["chi"] * q["phi"] if model.cleaning else 0
    b_normal = q["gamma"] * q["psi"] if model.cleaning else 0
    flux = dict(zip(model.state[:3], (-c2 * component + c2 * n * d_normal
                                     for n, component in zip(normal, cross(normal, h), strict=True)),
                    strict=True))
    flux.update(zip(MAGNETIC, (component + n * b_normal
                              for n, component in zip(normal, cross(normal, e), strict=True)),
                    strict=True))
    if model.cleaning:
        flux["phi"] = q["chi"] * e[j]
        flux["psi"] = c2 * q["gamma"] * h[j]
    return flux


def reference(model, axis, inputs=None):
    """Evaluate by indexing and vector operations, independently of source text."""
    if inputs is None:
        inputs = {name: Polynomial.variable(name)
                  for role in ("coordinates", "parameters", "state") for name in model.fields[role]}
    q = inputs
    if model.kind == "advection":
        velocity = "a" if len(model.axes) == 1 else "a" + axis
        flux = {"f": q[velocity] * q["f"]}
    elif model.kind == "burgers":
        flux = {"f": HALF * q["f"] * q["f"]}
    elif model.kind == "vlasov":
        speed = q["v" + axis] if axis in XYZ else q["q"] * q["E" + axis[1]] / q["m"]
        flux = {"f": speed * q["f"]}
    elif model.kind in ("euler", "isothermal", "mhd"):
        flux = fluid_flux(model, axis, q)
    elif model.kind == "maxwell":
        flux = maxwell_flux(model, axis, q)
    else:
        raise ValueError(f"unsupported flux model {model.kind}")
    return {"flux_" + name: flux.get(name, 0) for name in model.state}


def source_convention(model):
    if model.relativistic:
        return {
            "claim": "local GR flux convention",
            "fields": "E = alpha*D + beta cross B, H = alpha*B - beta cross D",
            "geometry": "supplied lapse and shift, Euclidean cross product, zero geometry flux",
            "transverse_flux": "F_D = -c^2*n cross H, F_B = n cross E",
            **({
                "cleaning_normal_addition": "c^2*chi*phi to F_D, gamma*psi to F_B",
                "cleaning_scalars": "F_phi = chi*E_n, F_psi = c^2*gamma*H_n",
            } if model.cleaning else {}),
        }
    if model.kind == "maxwell":
        return {
            "transverse_flux": "F_E = -c^2*n cross B, F_B = n cross E",
            **({
                "cleaning_normal_addition": "c^2*chi*phi to F_E, gamma*psi to F_B",
                "cleaning_scalars": "F_phi = chi*E_n, F_psi = c^2*gamma*B_n",
            } if model.cleaning else {}),
        }
    if model.kind == "mhd":
        return {
            "magnetic_permeability": "mu_0 = 1",
            **({
                "cleaning_normal_addition": "psi to F_B",
                "cleaning_scalar": "F_psi = chi^2*B_n",
                "energy": "E includes gas, kinetic and magnetic energy",
            } if model.cleaning else {}),
        }
    return {}


def constraint_fluxes(axis, q=None):
    """D,B comparison at the same scalar-flux prefactors as the GR convention."""
    if q is None:
        q = {name: Polynomial.variable(name) for name in ("c", "chi", "gamma", "D" + axis, "B" + axis)}
    return {"flux_phi": q["chi"] * q["D" + axis],
            "flux_psi": q["c"] * q["c"] * q["gamma"] * q["B" + axis]}


def diffusion_matrix(model, q):
    stem = "D" if model.kind == "advection" else "nu_"
    fields = [[stem + a + b for b in model.axes] for a in model.axes]
    if all(name in q for row in fields for name in row):
        return fields
    return []


def admissible(model, q):
    """Check domain conditions on the exact values delivered to C."""
    if not all(0 < abs(value) <= 8 for value in q.values()):
        return False
    if not all(q[name] > 0 for name in ("rho", "m", "c", "vt", "alpha", "D", "nu") if name in q):
        return False
    if "gas_gamma" in q and (q["gas_gamma"] <= 1 or pressure(model, q) <= 0):
        return False
    if model.kind == "mhd" and model.cleaning and not 0 < q["chi"] <= 1:
        return False
    if model.kind == "maxwell" and model.cleaning and not all(0 < q[p] <= q["c"] for p in ("chi", "gamma")):
        return False
    if model.relativistic:
        shift = tuple(q[name] for name in GEOMETRY[1:])
        if dot(shift, shift) >= q["alpha"] * q["alpha"]:
            return False
    if model.kind == "vlasov" and q["f"] <= 0:
        return False
    # Strict row diagonal dominance of the symmetric part gives positive diffusion.
    for i, row in enumerate(mat := diffusion_matrix(model, q)):
        if q[row[i]] <= sum(abs(q[name] + q[mat[j][i]]) / 2
                            for j, name in enumerate(row) if j != i):
            return False
    return True


def sample(model, axis, index):
    """Fixed dyadic, asymmetric samples with variation in mantissa and sign."""
    q = {}
    for role in ("coordinates", "parameters", "state"):
        for name in model.fields[role]:
            key = f"{SAMPLE_GENERATOR}/{model.prefix}/{axis}/{index // 2}/{name}".encode()
            digest = hashlib.sha256(key).digest()
            offset = 8 * (index % 2)
            bits = int.from_bytes(digest[offset:offset + 8], "big")
            # Complement signs within each pair, but draw magnitudes independently.
            magnitude = Fraction(32 + bits % 453, 512)
            q[name] = (-1 if (digest[16] + index) % 2 else 1) * magnitude
    for name in ("rho", "m", "c", "vt", "alpha"):
        if name in q:
            q[name] = Fraction(9, 8) + abs(q[name])
    for name in ("D", "nu"):
        if name in q:
            q[name] = abs(q[name])
    if model.relativistic:
        for name in GEOMETRY[1:]:
            q[name] /= 2
    if model.kind == "mhd" and index < 4:
        if index < 2:
            # A small normal velocity and dominant normal field give tension.
            q["mom" + axis] /= 8
            normal = "B" + axis
            q[normal] = Fraction(13, 8) if q[normal] > 0 else -Fraction(13, 8)
            for component in XYZ:
                if component != axis:
                    q["B" + component] /= 8
        else:
            q["B" + axis] /= 8
    if "gas_gamma" in q:
        q["gas_gamma"] = Fraction(5, 4) + abs(q["gas_gamma"]) / 2
        # Pick an exact dyadic positive internal-energy margin, near its floor
        # in some MHD probes to sample negative normal magnetic stress.
        kinetic = sum(value * value for name, value in q.items() if name.startswith("mom")) / (2 * q["rho"])
        magnetic = HALF * sum(q[name] * q[name] for name in MAGNETIC) if model.kind == "mhd" else 0
        lower = kinetic + magnetic + abs(q["energy"]) / 8
        count = lower * 1024
        q["energy"] = Fraction(count.numerator // count.denominator + 1, 1024)
    if "chi" in q:
        q["chi"] = Fraction(1, 8) + abs(q["chi"]) / 2
    if "gamma" in q:
        q["gamma"] = Fraction(1, 4) + abs(q["gamma"]) / 2
    if model.kind == "vlasov":
        # Flip only one of q and E across each pair to cover both force signs.
        q["q"] = -abs(q["q"]) if (index // 2) % 2 else abs(q["q"])
        q["f"] = abs(q["f"])
    for i, row in enumerate(diffusion_matrix(model, q)):
        for j, name in enumerate(row):
            q[name] = Fraction(5, 4) + abs(q[name]) if i == j else q[name] / 8

    values = {name: float(value) for name, value in q.items()}
    return values, {name: Fraction.from_float(value) for name, value in values.items()}
