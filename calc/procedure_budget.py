"""Standard Loss-Calculation Procedure: 7-category loss budget from PLECS measurements.

All PLECS values are averages over Tavg = 100*T_rep (166.7 us) after the
Steady-State Analysis converges (electrical + thermal steady state).

Usage:  python3 procedure_budget.py          -> prints the budget table, writes procedure_results.csv

Per load point, enter (from plecs/final5phase.plecs):
  hs_cond, hs_on, hs_off  : one high-side FET (W)   [HS Switch Px display: Pc.tot, Pon, Poff]
  ls_cond, ls_sw          : one low-side FET (W)    [LS Switch Px display: Pc.tot, Psw.tot]
  tj_hs, tj_ls            : junction temperatures (C)
  iph_dc, iph_rms         : per-PHASE inductor current, I_DC display and I_rms display (A)
  dI_scope                : per-phase ripple p-p read from the scope (A), or None to derive it
  ic_rms                  : output capacitor bank rms current (A)  [iC,rms display]
  pout                    : <v_o * i_o> (W)                         [Pout display]
All five phases read identically (checked at 100 A), so one phase is entered and
multiplied by N. Set per-phase lists instead if a load point shows imbalance.
"""
import csv
import math

N = 5                 # phases
LPAR = 2              # L4 inductors in parallel per phase
FS = 600e3
VGATE = 5.0
QG = 17.1e-9          # EPC2067 total gate charge (datasheet typ.)
NFET = 2 * N          # 10 FETs
# L4 (course part table): per physical inductor
L4 = dict(dcr=2.4e-3, drac=3.5e-3, p0=0.16, a=1.50, b=2.35, isat=14.4)
# Output bank: 5 x C2, ESR 4 mOhm each -> bank 0.8 mOhm
NC, ESR_C2 = 5, 4.0e-3

MEAS = {
    100: dict(hs_cond=0.0480, hs_on=0.3221, hs_off=0.1578, ls_cond=0.4975, ls_sw=0.2332,
              tj_hs=25.1332, tj_ls=25.1844, iph_dc=20.0229, iph_rms=20.4737,
              dI_scope=None, ic_rms=2.4363, pout=100.2293),
    75: dict(hs_cond=0.0276, hs_on=0.2870, hs_off=0.1290, ls_cond=0.2893, ls_sw=0.2334,
              tj_hs=25.1119, tj_ls=25.1319, iph_dc=15.0246, iph_rms=15.6083,
              dI_scope=None, ic_rms=2.4773, pout=75.2464),
    50: dict(hs_cond=0.0132, hs_on=0.2533, hs_off=0.1001, ls_cond=0.1399, ls_sw=0.2336,
              tj_hs=25.0925, tj_ls=25.0942, iph_dc=10.0098, iph_rms=10.8474,
              dI_scope=None, ic_rms=2.5184, pout=50.0979),
    25: dict(hs_cond=0.0047, hs_on=0.2342, hs_off=0.0710, ls_cond=0.0501, ls_sw=0.2462,
              tj_hs=25.0782, tj_ls=25.0748, iph_dc=5.0015, iph_rms=6.4870,
              dI_scope=None, ic_rms=2.5599, pout=25.0150),   # LS sw = Pon 0.2338 + Poff 0.0124 (valley < 0 A)
    10: dict(hs_cond=0.0023, hs_on=0.2341, hs_off=0.0535, ls_cond=0.0248, ls_sw=0.2637,
              tj_hs=25.0731, tj_ls=25.0728, iph_dc=1.9988, iph_rms=4.5613,
              dI_scope=None, ic_rms=2.5848, pout=9.9881),    # LS sw = Pon 0.2339 + Poff 0.0298
}


def budget(m):
    # inductor currents, per physical L4
    iph_ac2 = m["iph_rms"] ** 2 - m["iph_dc"] ** 2          # <i_ac^2> per phase
    dI_ph = m["dI_scope"] if m["dI_scope"] else math.sqrt(12 * iph_ac2)  # triangle: I_ac,rms = dI/sqrt(12)
    i_dc, i_rms, dI = m["iph_dc"] / LPAR, m["iph_rms"] / LPAR, dI_ph / LPAR
    iac2 = (dI ** 2) / 12
    i_pk = i_dc + dI / 2
    nl = N * LPAR
    fm = FS / 1e6

    fet_cond = N * (m["hs_cond"] + m["ls_cond"])
    fet_sw = N * (m["hs_on"] + m["hs_off"] + m["ls_sw"])
    gate = NFET * QG * VGATE * FS
    ind_dcr = nl * L4["dcr"] * i_rms ** 2
    ind_ac = nl * L4["drac"] * math.sqrt(fm) * iac2
    ind_core = nl * L4["p0"] * fm ** L4["a"] * (dI / 10.0) ** L4["b"]
    cap = ESR_C2 / NC * m["ic_rms"] ** 2                    # = sum over caps of ESR <i_c,k^2>
    cats = dict(fet_cond=fet_cond, fet_sw=fet_sw, gate=gate, ind_dcr=ind_dcr,
                ind_ac=ind_ac, ind_core=ind_core, cap_esr=cap)
    ploss = sum(cats.values())
    eta = m["pout"] / (m["pout"] + ploss)
    return dict(cats, ploss=ploss, eta=eta, pout=m["pout"], i_dc=i_dc, i_rms=i_rms,
                dI=dI, i_pk=i_pk, isat_ok=i_pk < L4["isat"], ic2=m["ic_rms"] ** 2,
                tj_max=max(m["tj_hs"], m["tj_ls"]))


ORDER = ["fet_cond", "fet_sw", "gate", "ind_dcr", "ind_ac", "ind_core", "cap_esr"]
LABEL = dict(fet_cond="FET conduction", fet_sw="FET switching", gate="Gate drive",
             ind_dcr="Inductor DCR", ind_ac="Inductor AC winding", ind_core="Inductor core",
             cap_esr="Capacitor ESR")

if __name__ == "__main__":
    res = {io: budget(m) for io, m in MEAS.items() if m}
    loads = sorted(res)
    print(f"{'Loss (W)':22s}" + "".join(f"{io:>10d} A" for io in loads))
    for k in ORDER:
        print(f"{LABEL[k]:22s}" + "".join(f"{res[io][k]:12.4f}" for io in loads))
    for k, lab, fmt in [("ploss", "Total loss (W)", "{:12.4f}"), ("pout", "Pout (W)", "{:12.4f}"),
                        ("eta", "Efficiency (%)", None), ("i_dc", "L4 I_DC (A)", "{:12.3f}"),
                        ("i_rms", "L4 I_rms (A)", "{:12.3f}"), ("dI", "L4 dI_pp (A)", "{:12.3f}"),
                        ("i_pk", "L4 I_pk (A)", "{:12.3f}"), ("ic2", "<iC^2> bank (A^2)", "{:12.3f}"),
                        ("tj_max", "Max Tj (C)", "{:12.3f}")]:
        if k == "eta":
            print(f"{lab:22s}" + "".join(f"{100*res[io]['eta']:12.2f}" for io in loads))
        else:
            print(f"{lab:22s}" + "".join(fmt.format(res[io][k]) for io in loads))
    with open("procedure_results.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Io"] + ORDER + ["ploss", "pout", "eta", "i_dc", "i_rms", "dI", "i_pk", "ic2", "tj_max"])
        for io in loads:
            r = res[io]
            w.writerow([io] + [f"{r[k]:.5f}" for k in ORDER] +
                       [f"{r[k]:.5f}" for k in ["ploss", "pout", "eta", "i_dc", "i_rms", "dI", "i_pk", "ic2", "tj_max"]])
