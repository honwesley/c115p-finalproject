import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"serif","font.size":8.5})
D=0.0876; T=1/600e3*1e6; N=5
SER=["#257de0","#f47230","#00b894","#f2a600","#ee7fac"]
INK2="#6b6b6b"
fig,ax=plt.subplots(figsize=(6.6,2.7),dpi=300)
t=np.linspace(0,2*T,4001)
rows=[]
for k in range(N):
    sh=k*T/N
    # symmetric PWM: on-pulse centered at sh + T/2 (approx)
    c=((t-sh)%T)
    hs=(np.abs(c-T/2)<D*T/2).astype(float)
    y0=(2*N-1-2*k)*1.0
    ax.fill_between(t, y0, y0+0.75*hs, step="pre", color=SER[k], lw=0)
    ax.plot(t, y0+0.75*hs, color=SER[k], lw=1)
    ax.text(-0.06, y0+0.3, f"$Q_{{H{k+1}}}$", ha="right", va="center")
    rows.append(y0)
# LS of phase 1 as complement
ls=1-(np.abs(((t)%T)-T/2)<D*T/2).astype(float)
y0=-1.0
ax.plot(t, y0+0.75*ls, color=INK2, lw=1)
ax.fill_between(t, y0, y0+0.75*ls, step="pre", color="#d9d9d9", lw=0)
ax.text(-0.06, y0+0.3, "$Q_{L1}$", ha="right", va="center")
for k in range(2*N+1):
    ax.axvline(k*T/N, color="#e6e6e6", lw=0.6, zorder=0)
ax.annotate("", xy=(T/2+D*T/2, rows[0]+1.0), xytext=(T/2-D*T/2, rows[0]+1.0), arrowprops=dict(arrowstyle="<->", lw=0.7))
ax.text(T/2, rows[0]+1.15, f"$DT_s$ = {D*T*1e3:.0f} ns", ha="center", va="bottom", fontsize=7.5)
ax.annotate("", xy=(T/2+T/N, rows[1]+1.0), xytext=(T/2, rows[1]+1.0), arrowprops=dict(arrowstyle="<->", lw=0.7))
ax.text(T/2+T/(2*N), rows[1]+1.15, "$T_s/5$ = 333 ns (72$^\\circ$)", ha="left", va="bottom", fontsize=7.5)
ax.set_xlim(-0.02, 2*T); ax.set_ylim(-1.3, 2*N+0.5)
ax.set_yticks([]); ax.set_xlabel("Time ($\\mu$s)   [$T_s$ = 1.667 $\\mu$s, $f_s$ = 600 kHz, $D$ = 0.0876 at 100 A]")
for s in ["left","right","top"]: ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig("switching_sequence.png")
