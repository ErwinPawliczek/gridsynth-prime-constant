"""Where does pygridsynth 2.0.0 spend time? cProfile of gridsynth_gates over random angles."""
import cProfile, pstats, random, math, sys, json, time
from pygridsynth.gridsynth import gridsynth_gates
l10=int(sys.argv[1]); N=int(sys.argv[2])
rng=random.Random(12345+l10)
pr=cProfile.Profile(); t0=time.perf_counter()
pr.enable()
for _ in range(N):
    gridsynth_gates(theta=rng.uniform(0,2*math.pi), epsilon=f"1e-{l10}")
pr.disable(); wall=time.perf_counter()-t0
st=pstats.Stats(pr); tot=st.total_tt
want=["to_upright_set_pair","to_upright_ellipse_pair","solve_TDGP","diophantine_dyadic","_is_prime","_find_factor","decompose_domega_unitary","gridsynth_gates"]
out={"l10":l10,"N":N,"wall_s":wall,"profiled_total_s":tot}
for (f,l,name),(cc,nc,tt,ct,callers) in st.stats.items():
    if name in want and ("pygridsynth" in f):
        out.setdefault(name,{"cum_s":0,"calls":0}); out[name]["cum_s"]+=ct; out[name]["calls"]+=nc
print(json.dumps(out,indent=1))
