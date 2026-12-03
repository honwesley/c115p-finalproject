"""
C115P Final Project -- analytical loss / cost / volume calculator
12 V -> 1 V, 100 A, N-phase interleaved synchronous buck.

Every formula follows the course Reference Sheet and Standard Loss-Calculation
Procedure, except FET switching loss: that is not hand-calculable, so it uses
per-cycle switching energies measured in PLECS with the official EPC models
(see CAL below) and interpolated linearly in current.

Usage:
    python3 loss_calculator.py            # sweep, print best designs, write CSVs
    python3 loss_calculator.py --design   # evaluate DESIGN (edit below) at all loads

Outputs (same folder): sweep_results.csv, design_report.txt
"""
import argparse
import csv
import math
import os
from functools import lru_cache

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- spec
VIN, VOUT = 12.0, 1.0
LOADS = [10, 25, 50, 75, 100]          # A
RIPPLE_LIMIT = 10e-3                   # V p-p at 100 A
RIPPLE_TARGET = 8e-3                   # design margin used for sizing caps
BUDGET = 50.0                          # $
VGATE = 5.0                            # V, for gate loss Q_G * 5 V * f

# ---------------------------------------------------------------- components
# FETs: R_on = vendor-model typical (what PLECS uses), Q_G course value, price
FETS = {
    "EPC2066": dict(ron=0.8e-3, qg=25.0e-9, qoss=59e-9, price=3.00),
    "EPC2067": dict(ron=1.3e-3, qg=17.1e-9, qoss=37e-9, price=2.30),
}
# Capacitors: C (F), ESR (ohm), volume (mm^3), price ($), voltage rating
CAPS = {
    "C1": dict(c=4e-6,  esr=8.0e-3, vol=1.4,  price=0.03, vrating=6.3),
    "C2": dict(c=18e-6, esr=4.0e-3, vol=4.2,  price=0.06, vrating=6.3),
    "C3": dict(c=75e-6, esr=3.0e-3, vol=11.0, price=0.25, vrating=6.3),
}
# Inductors: L (H), DCR (ohm), Isat (A), volume, price, dRac (ohm), P0 (W), alpha, beta
INDS = {
    "L1": dict(l=80e-9,  dcr=2.2e-3, isat=16.0, vol=27.7, price=0.70, drac=5.0e-3, p0=0.10, a=1.45, b=2.30),
    "L2": dict(l=176e-9, dcr=4.1e-3, isat=10.1, vol=27.7, price=0.70, drac=7.0e-3, p0=0.18, a=1.55, b=2.40),
    "L3": dict(l=104e-9, dcr=1.8e-3, isat=19.5, vol=57.3, price=0.90, drac=2.5e-3, p0=0.08, a=1.40, b=2.25),
    "L4": dict(l=216e-9, dcr=2.4e-3, isat=14.4, vol=57.3, price=0.90, drac=3.5e-3, p0=0.16, a=1.50, b=2.35),
    "L5": dict(l=36e-9,  dcr=0.8e-3, isat=30.0, vol=57.3, price=0.90, drac=1.5e-3, p0=0.03, a=1.35, b=2.20),
}

# ---------------------------------------------------------------- switching calibration
# Per-cycle switching energy for ONE device, measured in PLECS (12 V input,
# EPC model defaults, 25 C boundaries). Each entry: list of (current A, energy J).
#   hs_on : high-side turn-on,  keyed to the inductor VALLEY current
#   hs_off: high-side turn-off, keyed to the inductor PEAK current
#   ls    : low-side switching energy (PLECS "Psw.tot" of the LS), keyed to PEAK current
# With 1 point the energy is scaled in proportion to current; with >= 2 points a
# straight line is fitted. ADD MORE POINTS from PLECS runs to tighten the model.
CAL = {
    "EPC2067": {
        # test1phase.plecs: 1 MHz, 12.5 A/phase, L3: valley ~7.6 A, peak ~16.5 A
        # calibration_600k.plecs Run A: 600 kHz, Pout 20, 108 nH: valley 12.0 A, peak 26.2 A (scope)
        #   HS Pon 0.3177 W, HS Poff 0.1507 W, LS Psw 0.2332 W
        # calibration_600k.plecs Run C: 600 kHz, Pout 10, 108 nH: valley ~2.7 A, peak ~16.8 A
        #   (open-loop estimate; the same estimate matched Run A's scope within 0.1 A)
        #   HS Pon 0.2529 W, HS Poff 0.0980 W, LS Psw 0.2336 W
        "hs_on":  [(7.6, 0.4774e-6), (12.0, 0.3177 / 600e3), (2.7, 0.2529 / 600e3)],
        "hs_off": [(16.5, 0.1591e-6), (26.2, 0.1507 / 600e3), (16.8, 0.0980 / 600e3)],
        "ls":     [(16.5, 0.3893e-6), (26.2, 0.2332 / 600e3), (16.8, 0.2336 / 600e3)],
    },
    # EPC2066: one PLECS point (calibration_600k.plecs Run B: both FETs EPC2066, 600 kHz,
    # Pout 20, 108 nH; valley ~12.2 A, peak ~26.3 A). Each term uses the EPC2067 curve
    # shape scaled to match this point (energies per cycle = W / 600e3).
    #   HS Pon 0.5295 W, HS Poff 0.2325 W, LS Psw 0.3825 W
    # NOTE: only same-part pairs were simulated; mixed pairs (e.g. 2067 HS + 2066 LS)
    # are approximate because each device's switching energy also depends on the
    # output charge of the opposite device.
    "EPC2066": {"scale_of": "EPC2067",
                "hs_on":  (12.2, 0.5295 / 600e3),
                "hs_off": (26.3, 0.2325 / 600e3),
                "ls":     (26.3, 0.3825 / 600e3)},
}
PROVISIONAL = set()


def _fit(points):
    """Return E(I) from calibration points: proportional (1 pt) or linear fit (>= 2)."""
    if len(points) == 1:
        i0, e0 = points[0]
        return lambda i: e0 * max(i, 0.0) / i0
    xs, ys = zip(*points)
    k, c = np.polyfit(xs, ys, 1)
    return lambda i: max(c + k * max(i, 0.0), 0.0)


def _energy_models():
    models = {}
    for part, cal in CAL.items():
        if "scale_of" not in cal:
            models[part] = {k: _fit(v) for k, v in cal.items()}
    for part, cal in CAL.items():
        if "scale_of" in cal:
            base = models[cal["scale_of"]]
            m = {}
            for k in ("hs_on", "hs_off", "ls"):
                i0, e0 = cal[k]
                r = e0 / base[k](i0)
                m[k] = (lambda f, r: (lambda i: r * f(i)))(base[k], r)
            models[part] = m
    return models


EMODEL = _energy_models()


def e_sw(part, kind, i_total, npar):
    """Energy per cycle for npar paralleled devices sharing current i_total."""
    return npar * EMODEL[part][kind](i_total / npar)


# ---------------------------------------------------------------- interleaved ripple
SAMPLES = 2400


@lru_cache(maxsize=None)
def ripple_shape(n_ph, d_q):
    """Summed AC inductor-current waveform of n_ph interleaved phases, each with
    unit peak-to-peak triangular ripple, duty d. Returns (pp, rms, pp_of_charge)
    where pp_of_charge is the p-p of integral(i) d(t/T) (for the C term)."""
    d = d_q / 1000.0
    t = np.arange(SAMPLES) / SAMPLES
    total = np.zeros(SAMPLES)
    for k in range(n_ph):
        x = (t - k / n_ph) % 1.0
        tri = np.where(x < d, x / d, 1.0 - (x - d) / (1.0 - d))   # 0..1
        total += tri
    w = total - total.mean()
    q = np.cumsum(w) / SAMPLES
    q -= q.mean()
    return w, q


def ripple_pp(n_ph, d, di, esr_b, c_b, fs):
    w, q = ripple_shape(n_ph, int(round(d * 1000)))
    v = di * (esr_b * w + q / (c_b * fs))
    return float(v.max() - v.min())


def cap_current_rms(n_ph, d, di):
    w, _ = ripple_shape(n_ph, int(round(d * 1000)))
    return di * float(np.sqrt(np.mean(w ** 2)))


# ---------------------------------------------------------------- one design
def evaluate(d, io):
    """d: design dict. Returns loss breakdown dict at output current io (A)."""
    n = d["phases_active"](io) if callable(d.get("phases_active")) else d["N"]
    ind = INDS[d["L"]]
    s, p = d["Lser"], d["Lpar"]
    l_eff = ind["l"] * s / p
    r_l = ind["dcr"] * s / p
    hs, ls = FETS[d["hs"]], FETS[d["ls"]]
    nh, nl = d["nhs"], d["nls"]
    ron_h, ron_l = hs["ron"] / nh, ls["ron"] / nl
    fs = d["fs"]

    iph = io / n
    # duty including DC drops (FET R_on + inductor DCR)
    duty = (VOUT + iph * (ron_l + r_l)) / (VIN - iph * (ron_h - ron_l))
    # ripple from the on-interval: (Vin - Vout - drops) * D * T / L
    di = (VIN - VOUT - iph * (ron_h + r_l)) * duty / (l_eff * fs)
    i_pk, i_val = iph + di / 2, iph - di / 2
    irms2 = iph ** 2 + di ** 2 / 12

    # FET conduction
    p_cond = n * irms2 * (ron_h * duty + ron_l * (1 - duty))
    # FET switching (PLECS-calibrated energies)
    e_cycle = (e_sw(d["hs"], "hs_on", i_val, nh) + e_sw(d["hs"], "hs_off", i_pk, nh)
               + e_sw(d["ls"], "ls", i_pk, nl))
    p_sw = n * e_cycle * fs
    # gate: Q_G * 5 V * f per physical FET
    p_gate = n * (nh * hs["qg"] + nl * ls["qg"]) * VGATE * fs

    # inductors, per physical part (parallel parts share current and ripple)
    i_dc_part, di_part = iph / p, di / p
    iac2_part = di_part ** 2 / 12
    irms2_part = i_dc_part ** 2 + iac2_part
    nparts = n * s * p
    f_m = fs / 1e6
    p_dcr = nparts * ind["dcr"] * irms2_part
    p_ac = nparts * ind["drac"] * math.sqrt(f_m) * iac2_part
    p_core = nparts * ind["p0"] * f_m ** ind["a"] * (di_part / 10.0) ** ind["b"]

    # output capacitor bank (balanced sharing, P = ESR <i^2> / n)
    cap = CAPS[d["C"]]
    nc = d["nC"]
    i_c_rms = cap_current_rms(n, duty, di)
    p_cap = cap["esr"] / nc * i_c_rms ** 2
    v_pp = ripple_pp(n, duty, di, cap["esr"] / nc, cap["c"] * nc, fs)

    p_loss = p_cond + p_sw + p_gate + p_cap + p_dcr + p_ac + p_core
    pout = VOUT * io
    return dict(
        io=io, n_active=n, duty=duty, di=di, i_pk=i_pk, i_val=i_val,
        isat_ok=(i_pk / p) < ind["isat"], ripple_pp=v_pp,
        fet_cond=p_cond, fet_sw=p_sw, gate=p_gate, cap_esr=p_cap,
        ind_dcr=p_dcr, ind_ac=p_ac, ind_core=p_core,
        p_loss=p_loss, pout=pout, eta=pout / (pout + p_loss),
    )


def cost_volume(d):
    ind, cap = INDS[d["L"]], CAPS[d["C"]]
    nL = d["N"] * d["Lser"] * d["Lpar"]
    cost = (d["N"] * (d["nhs"] * FETS[d["hs"]]["price"] + d["nls"] * FETS[d["ls"]]["price"])
            + nL * ind["price"] + d["nC"] * cap["price"])
    vol = nL * ind["vol"] + d["nC"] * cap["vol"]
    return cost, vol


def eff_points(eta):
    return 15 * min(1.0, max(0.0, (eta - 0.82) / 0.10))


# ---------------------------------------------------------------- sweep
def min_caps(base, cap_id):
    """Smallest cap count meeting RIPPLE_TARGET at 100 A (ripple ~ 1/n)."""
    trial = dict(base, C=cap_id, nC=1)
    r1 = evaluate(trial, 100)["ripple_pp"]
    return max(1, math.ceil(r1 / RIPPLE_TARGET))


def sweep():
    fs_grid = sorted(set([round(f, -3) for f in
                          list(np.arange(200e3, 1.0e6 + 1, 50e3)) + list(np.arange(1.1e6, 2.0e6 + 1, 100e3))]))
    lconfigs = [(1, 1), (1, 2), (2, 1)]
    rows = []
    for N in range(3, 13):
        for L in INDS:
            for (s, p) in lconfigs:
                for fs in fs_grid:
                    for hs in FETS:
                        for ls in FETS:
                            for nh, nl in [(1, 1), (1, 2)]:
                                base = dict(N=N, L=L, Lser=s, Lpar=p, fs=fs, hs=hs, ls=ls,
                                            nhs=nh, nls=nl, C="C3", nC=1)
                                r100 = evaluate(base, 100)
                                if not r100["isat_ok"]:
                                    continue
                                # all loads must respect Isat too (worst is 100 A)
                                for cap_id in CAPS:
                                    nc = min_caps(base, cap_id)
                                    dsg = dict(base, C=cap_id, nC=nc)
                                    cost, vol = cost_volume(dsg)
                                    if cost > BUDGET:
                                        continue
                                    r = evaluate(dsg, 100)
                                    rows.append(dict(dsg, cost=cost, vol=vol, **r))
    return rows


def pareto(rows):
    """Non-dominated designs on (eta max, cost min, vol min)."""
    rows = sorted(rows, key=lambda r: (-r["eta"], r["cost"], r["vol"]))
    front = []
    for r in rows:
        if not any(f["eta"] >= r["eta"] and f["cost"] <= r["cost"] and f["vol"] <= r["vol"]
                   for f in front):
            front.append(r)
    return front


def label(r):
    lc = r["L"] if (r["Lser"], r["Lpar"]) == (1, 1) else \
        f'{r["Lpar"]}x{r["L"]} par' if r["Lpar"] > 1 else f'{r["Lser"]}x{r["L"]} ser'
    fets = f'{r["hs"][-4:]}/{r["ls"][-4:]}' + ('' if r["nls"] == 1 else f' (LSx{r["nls"]})')
    return f'N={r["N"]:2d} {lc:11s} fs={r["fs"]/1e3:5.0f}k {fets:16s} {r["nC"]:3d}x{r["C"]}'


# ---------------------------------------------------------------- reports
LOSS_KEYS = ["fet_cond", "fet_sw", "gate", "cap_esr", "ind_dcr", "ind_ac", "ind_core"]


def design_table(d):
    out = []
    cost, vol = cost_volume(d)
    out.append(f"Design: {label(dict(d))}   cost ${cost:.2f}   passive volume {vol:.1f} mm^3   "
               f"rho {100/(vol/1000):.0f} W/cm^3")
    out.append(f"{'Quantity':18s}" + "".join(f"{io:>9d}A" for io in LOADS))
    res = [evaluate(d, io) for io in LOADS]
    for k in ["n_active", "duty", "di", "i_pk", "ripple_pp"]:
        fmt = {"n_active": "{:10d}", "duty": "{:10.4f}", "di": "{:10.2f}",
               "i_pk": "{:10.2f}", "ripple_pp": "{:10.4f}"}[k]
        out.append(f"{k:18s}" + "".join(fmt.format(r[k]) for r in res))
    for k in LOSS_KEYS + ["p_loss"]:
        out.append(f"{k + ' (W)':18s}" + "".join(f"{r[k]:10.3f}" for r in res))
    out.append(f"{'eta (%)':18s}" + "".join(f"{100*r['eta']:10.2f}" for r in res))
    ok = all(r["isat_ok"] for r in res) and res[-1]["ripple_pp"] < RIPPLE_LIMIT and cost <= BUDGET
    out.append(f"Requirements met (Isat all loads, ripple<10 mV @100 A, cost<=$50): {ok}")
    out.append(f"Efficiency points at 100 A: {eff_points(res[-1]['eta']):.2f} / 15")
    return "\n".join(out)


def comparison_tables(d):
    out = ["", "FET comparison at the design operating point (100 A):",
           f"{'HS/LS':18s}{'cond W':>9s}{'sw W':>9s}{'gate W':>9s}{'total W':>9s}{'eta %':>8s}{'cost $':>8s}"]
    for hs in FETS:
        for ls in FETS:
            dd = dict(d, hs=hs, ls=ls)
            r = evaluate(dd, 100)
            tot = r["fet_cond"] + r["fet_sw"] + r["gate"]
            out.append(f"{hs[-4:]+'/'+ls[-4:]:18s}{r['fet_cond']:9.3f}{r['fet_sw']:9.3f}{r['gate']:9.3f}"
                       f"{tot:9.3f}{100*r['eta']:8.2f}{cost_volume(dd)[0]:8.2f}")
    out += ["", "Inductor comparison (same N, fs, FETs; 100 A):",
            f"{'option':14s}{'dI A':>7s}{'Ipk/part':>9s}{'Isat':>6s}{'DCR W':>8s}{'AC W':>7s}{'core W':>8s}"
            f"{'eta %':>7s}{'vol':>7s}{'cost $':>8s}"]
    for L in INDS:
        for (s, p) in [(1, 1), (1, 2), (2, 1)]:
            dd = dict(d, L=L, Lser=s, Lpar=p)
            r = evaluate(dd, 100)
            cost, vol = cost_volume(dd)
            name = L if (s, p) == (1, 1) else (f"2x{L} par" if p > 1 else f"2x{L} ser")
            flag = "" if r["isat_ok"] else "  SAT!"
            out.append(f"{name:14s}{r['di']:7.2f}{r['i_pk']/p:9.2f}{INDS[L]['isat']:6.1f}{r['ind_dcr']:8.3f}"
                       f"{r['ind_ac']:7.3f}{r['ind_core']:8.3f}{100*r['eta']:7.2f}{vol:7.0f}{cost:8.2f}{flag}")
    return "\n".join(out)


# ---------------------------------------------------------------- design to evaluate
# Edit this once you pick a design; run with --design.
DESIGN = dict(N=5, L="L4", Lser=1, Lpar=2, fs=600e3, hs="EPC2067", ls="EPC2067",
              nhs=1, nls=1, C="C2", nC=5)


def check_against_plecs():
    """Single-phase sanity test conditions (test1phase.plecs)."""
    d = dict(N=1, L="L3", Lser=1, Lpar=1, fs=1e6, hs="EPC2067", ls="EPC2067",
             nhs=1, nls=1, C="C3", nC=1)
    r = evaluate(d, 12.5)
    return (f"Check vs PLECS single phase (12.5 A, 1 MHz): cond {r['fet_cond']:.3f} W "
            f"(PLECS 0.197), sw {r['fet_sw']:.3f} W (PLECS 1.026), dI {r['di']:.2f} A (PLECS ~8.9), "
            f"ripple {1e3*r['ripple_pp']:.1f} mV (PLECS ~29)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", action="store_true", help="evaluate DESIGN only")
    args = ap.parse_args()

    lines = [check_against_plecs()]
    if PROVISIONAL:
        lines.append(f"NOTE: switching energies for {', '.join(sorted(PROVISIONAL))} are PROVISIONAL "
                     f"(scaled from EPC2067). Add PLECS points to CAL.")
    if args.design:
        lines += ["", design_table(DESIGN), comparison_tables(DESIGN)]
        print("\n".join(lines))
        return

    rows = sweep()
    front = pareto(rows)
    keys = ["N", "L", "Lser", "Lpar", "fs", "hs", "ls", "nhs", "nls", "C", "nC", "cost", "vol",
            "eta", "p_loss", "duty", "di", "i_pk", "ripple_pp"] + LOSS_KEYS
    with open(os.path.join(HERE, "sweep_results.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=keys + ["pareto"], extrasaction="ignore")
        wr.writeheader()
        fs_ids = {id(r) for r in front}
        for r in sorted(rows, key=lambda r: -r["eta"]):
            wr.writerow(dict(r, pareto=id(r) in fs_ids))

    lines += ["", f"Feasible designs (<= ${BUDGET:.0f}, Isat ok, caps sized for {RIPPLE_TARGET*1e3:.0f} mV): {len(rows)}",
              f"Pareto-optimal (eta, cost, volume): {len(front)}", "",
              "Best efficiency within budget:"]
    hdr = f"  {'design':52s}{'eta %':>7s}{'pts':>6s}{'cost $':>8s}{'vol mm3':>9s}{'Ploss W':>8s}"
    lines.append(hdr)
    for r in sorted(rows, key=lambda r: -r["eta"])[:12]:
        lines.append(f"  {label(r):52s}{100*r['eta']:7.2f}{eff_points(r['eta']):6.2f}{r['cost']:8.2f}"
                     f"{r['vol']:9.0f}{r['p_loss']:8.2f}")
    for title, key in [("Cheapest designs >= 90% efficient:", "cost"), ("Smallest-volume designs >= 90% efficient:", "vol")]:
        lines += ["", title, hdr]
        for r in sorted([r for r in rows if r["eta"] >= 0.90], key=lambda r: (r[key], -r["eta"]))[:8]:
            lines.append(f"  {label(r):52s}{100*r['eta']:7.2f}{eff_points(r['eta']):6.2f}{r['cost']:8.2f}"
                         f"{r['vol']:9.0f}{r['p_loss']:8.2f}")
    lines += ["", design_table(DESIGN), comparison_tables(DESIGN)]
    text = "\n".join(lines)
    with open(os.path.join(HERE, "design_report.txt"), "w") as f:
        f.write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
