"""Derived Redwood reporting only; the numerical evidence remains authoritative."""
from math import isfinite

LABELS = {
    "tension_zz": "Tension ZZ",
    "compression_zz": "Compression ZZ",
    "shear_yz": "Shear YZ (absolute)",
    "shear_xz": "Shear XZ (absolute)",
    "resultant_shear": "Resultant longitudinal shear",
    "expanded_interior": "Expanded interior (primary QoIs)",
}
PRIMARY = dict(tension_zz="tension", compression_zz="compression", shear_yz="shear")
SUPPLEMENTAL = dict(shear_xz="absolute_xz", resultant_shear="resultant")
STATUS_SCOPE = "Legacy project screen: primary scheduled QoIs, expanded interior, material limits and (study only) common D3 checks; XZ and resultant convergence reported separately."


def decision(eligible, failed):
    if type(eligible) is not int or type(failed) is not int or not 0 <= failed <= eligible:
        raise ValueError("Invalid eligibility/failure counts")
    return "FAIL" if failed else "PASS" if eligible else "INSUFFICIENT_DATA"


def combine(*statuses):
    if not statuses or any(s not in ("PASS", "FAIL", "INSUFFICIENT_DATA") for s in statuses):
        raise ValueError("Unknown or missing QoI decision")
    return "FAIL" if "FAIL" in statuses else "INSUFFICIENT_DATA" if "INSUFFICIENT_DATA" in statuses else "PASS"


def exceeds(peak):
    if peak == "infinite":
        return True
    if type(peak) not in (int, float) or not isfinite(peak) or peak < 0:
        raise ValueError("Invalid QoI maximum")
    return peak > 2


def pointwise(item, total, *, supplemental=False):
    eligible, failed, peak = (item[k] for k in ("eligible", "failed", "max_pct"))
    status = decision(eligible, failed)
    if (eligible > total or exceeds(peak) != bool(failed) or (not eligible and peak != 0)
            or (supplemental and item["status"] != status)
            or (not supplemental and item["passed"] is not (status == "PASS"))):
        raise ValueError("Supplemental shear or primary QoI evidence mismatch")
    return dict(status=status, max_pct=peak, eligible=eligible, failed=failed)


def material_status(within):
    if type(within) is not bool:
        raise ValueError("Invalid material decision")
    return "PASS" if within else "FAIL"


def pair_fields(report):
    total = report["samples_per_component"]
    rows = {k: pointwise(report[v], total) for k, v in PRIMARY.items()}
    rows.update({k: pointwise(report["supplemental_shear"][v], total, supplemental=True)
                 for k, v in SUPPLEMENTAL.items()})
    interior = report["interior"]
    change = interior["peaks"]["change_pct"]
    failed = exceeds(change["maximum"])
    eligible = interior["has_eligible"]
    if type(eligible) is not bool or change["failed"] is not failed or (not eligible and change["maximum"] != 0):
        raise ValueError("Invalid expanded interior convergence evidence")
    rows["expanded_interior"] = dict(status=decision(int(eligible), int(failed)), max_pct=change["maximum"])
    scheduled = material_status(report["within_references"])
    expanded = material_status(not any(v["failed"] for k,v in interior["peaks"].items() if k != "change_pct"))
    return dict(qoi_results=rows, material_compliance=dict(scheduled=scheduled, expanded_interior=expanded,
                status=combine(scheduled, expanded)), status_scope=STATUS_SCOPE)


def common_fields(common):
    def grid(report):
        eligible, failed = report["eligible"], report["failed"]
        if len(eligible) != 3 or len(failed) != 2 or any(len(row) != 3 for row in failed):
            raise ValueError("Incomplete common-grid counts")
        states = {name: combine(*(decision(e,f) for e,f in zip(eligible,row)))
                  for name,row in zip(("D1_D2","D2_D3"),failed)}
        material = material_status(report["within_references"])
        convergence = combine(*states.values())
        return dict(**states, convergence=convergence, material=material)
    scheduled, gauss = grid(common), grid(common["gauss"])
    return dict(scheduled=scheduled, gauss=gauss,
                convergence=combine(scheduled["convergence"], gauss["convergence"]),
                material=combine(scheduled["material"], gauss["material"]))


def study_fields(pairs, common):
    if [r["pair"] for r in pairs] != ["D1_D2", "D2_D3"]:
        raise ValueError("Missing density pair")
    for report in pairs:
        validate_fields(report, pair_fields(report))
    left, right = (r["qoi_results"] for r in pairs)
    rows = {key: dict(D1_D2=left[key], D2_D3=right[key],
                      both_transitions=combine(left[key]["status"], right[key]["status"])) for key in LABELS}
    common_result = common_fields(common)
    material = {r["pair"]: r["material_compliance"]["status"] for r in pairs}
    material["common_d3"] = common_result["material"]
    material["status"] = combine(*material.values())
    return dict(qoi_results=rows, common_validation=common_result,
                material_compliance=material, status_scope=STATUS_SCOPE)


def validate_fields(report, expected):
    if any(report.get(k) != value for k,value in expected.items()):
        raise ValueError("Supplemental shear or other QoI reporting summary mismatch")


def cell(row):
    peak = row["max_pct"]
    value = "unbounded" if peak == "infinite" else f"{peak:.8g}%"
    return f"{row['status']} ({value})"


def print_pair(report):
    print(f"{report['pair']} | individual convergence (2%, 3 psi floor)", flush=True)
    for key,label in LABELS.items():
        print(f"  {label:36} {cell(report['qoi_results'][key])}", flush=True)
    print("  Material compliance:", report["material_compliance"]["status"], flush=True)


def print_study(report):
    print("Individual QoI convergence | each pair and both transitions", flush=True)
    print(f"{'QoI':36} {'D1-D2':34} {'D2-D3':34} Both", flush=True)
    for key,label in LABELS.items():
        row = report["qoi_results"][key]
        print(f"{label:36} {cell(row['D1_D2']):34} {cell(row['D2_D3']):34} {row['both_transitions']}", flush=True)
    print("Common D3 convergence (primary QoIs):", report["common_validation"]["convergence"], flush=True)
    print("Material compliance (all checks):", report["material_compliance"]["status"], flush=True)
    print("Legacy project screen:", report["status"], flush=True)
