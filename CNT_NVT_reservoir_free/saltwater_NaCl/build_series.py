from build_cnt10_saltwater_8nm import *
import build_cnt10_saltwater_8nm as base
import build as template
from itertools import combinations

def sample(ref,center,radius,pairs):
    f=ref/'NPT/continue_20ns_to_500ns/npt_20ns_to_500ns.part0002'
    u=mda.Universe(str(f)+'.gro',str(f)+'.xtc')
    wall=u.select_atoms('resname CNT')
    ow=u.select_atoms('name OW').indices[:,None]+np.arange(3)
    assert np.all(u.atoms.names[ow]==['OW','HW1','HW2'])
    na,cl=(u.select_atoms('resname '+x) for x in ('Na','Cl'))
    samples=[]
    for frame in np.linspace(145000,235000,91,dtype=int):
        ts=u.trajectory[frame]
        assert 300000<=ts.time<=500000
        box=ts.dimensions[:3]/10
        c=wall.positions.mean(axis=0,dtype=float)/10
        def slab(x):
            d=x-c
            d-=box*np.rint(d/box)
            mask=(abs(d[:,2])<2)&(np.linalg.norm(d[:,:2],axis=1)<radius)
            return mask,d[mask]+[*center,2]
        xyz=ts.positions[ow]/10
        mask,o=slab(xyz[:,0])
        delta=xyz[mask]-xyz[mask,:1]
        delta-=box*np.rint(delta/box)
        samples.append((float(ts.time),o[:,None]+delta,tuple(slab(g.positions/10)[1] for g in (na,cl))))
    return samples

def pack(samples,n,m,carbon,box,seed):
    rng=np.random.default_rng(seed)
    wall=cKDTree(carbon%box,boxsize=box)
    choices=[]
    for a,b in combinations(samples,2):
        nw=len(a[1])+len(b[1])
        ni=[len(x)+len(y) for x,y in zip(a[2],b[2])]
        if nw>=n and min(ni)>=m:
            choices.append((sum(ni)-2*m+abs(len(a[1])-len(b[1]))*.1,a,b))
    fallback=None
    for _,a,b in sorted(choices,key=lambda p:p[0]):
        def combine(x,y):
            return np.concatenate([x,y+[0,0,4]])
        ions=[]
        for x,y in zip(a[2],b[2]):
            q=combine(x,y)
            ions.append(q[rng.choice(len(q),m,replace=False)])
        ion=np.vstack(ions)
        if m and (wall.query(ion%box)[0].min()<.245 or cKDTree(ion%box,boxsize=box).query_pairs(.245)):continue
        w=combine(a[1],b[1])
        o=w[:,0]%box
        keep=wall.query(o)[0]>=.233
        if m:keep &= cKDTree(ion%box,boxsize=box).query(o)[0]>=.222
        for i,j in sorted(cKDTree(o,boxsize=box).query_pairs(.223)):
            if keep[i] and keep[j]:keep[rng.choice([i,j])]=False
        if keep.sum()<n:
            if fallback is None or keep.sum()>fallback[0]:
                fallback=(keep.sum(),w,keep,ions,ion,a[0],b[0])
            continue
        w=w[rng.choice(np.flatnonzero(keep),n,replace=False)]
        sites=np.vstack([w[:,0],ion])%box
        left=sites[:,2]<4
        gap=cKDTree(sites[left],boxsize=box).query(sites[~left])[0].min()
        return w,ions,[a[0],b[0]],float(gap)
    if fallback is None: raise ValueError(f'No usable frames for {n=} {m=}')
    count,w,keep,ions,ion,ta,tb=fallback
    print('Repairing', n-count, 'seam contacts',flush=True)
    kept=list(w[keep])
    candidates=w[~keep]
    for molecule in candidates:
        sites=np.vstack([np.asarray(kept)[:,0],ion])%box
        trial=molecule[0]+rng.normal(size=(5000,3))*.11
        dist=cKDTree(sites,boxsize=box).query(trial%box)[0]
        ok=(dist>.224)&(wall.query(trial%box)[0]>.24)&(np.linalg.norm(trial[:,:2]-carbon[:,:2].mean(0),axis=1)<np.linalg.norm(carbon[0,:2]-carbon[:,:2].mean(0))-.2)
        if not ok.any(): continue
        best=trial[ok][np.argmin(np.linalg.norm(trial[ok]-molecule[0],axis=1))]
        kept.append(molecule-molecule[0]+best%box)
        if len(kept)==n:break
    if len(kept)!=n: raise ValueError(f'Only packed {len(kept)} of {n}')
    sites=np.vstack([np.asarray(kept)[:,0],ion])%box
    left=sites[:,2]<4
    gap=cKDTree(sites[left],boxsize=box).query(sites[~left])[0].min()
    return np.asarray(kept),ions,[ta,tb],float(gap)
def reference_row(path, concentration):
    with path.open(newline="") as handle:
        return next(row for row in csv.DictReader(handle)
                    if row["CNT"] == f"({idx},{idx})" and row["nominal_concentration"] == concentration)


def write_inputs(output, reference, label, carbon, water, ions, box, seed):
    pair_count = len(ions[0])
    if len(ions[1]) != pair_count:
        raise ValueError("Na and Cl counts must match.")
    atom_lines = []

    def add_atoms(resid, resname, names, positions):
        for name, (x, y, z) in zip(names, positions):
            atom_lines.append(f"{resid:5d}{resname:<5}{name:>5}{len(atom_lines) + 1:5d}"
                              f"{x:8.3f}{y:8.3f}{z:8.3f}\n")

    add_atoms(1, "CNT", ["C"] * len(carbon), carbon)
    resid = 1
    for molecule in water:
        resid += 1
        add_atoms(resid, "SOL", ("OW", "HW1", "HW2"), molecule)
    for name, positions in zip(ION_NAMES, ions):
        for position in positions:
            resid += 1
            add_atoms(resid, name, (name,), (position,))

    title = f"Periodic 8 nm CNT({idx},{idx}), {label} reservoir reference, {pair_count} NaCl pairs"
    (output / "out.gro").write_text(f"{title}\n{len(atom_lines):5d}\n" + "".join(atom_lines)
                                   + "".join(f"{value:12.5f}" for value in box) + "\n")
    top = (reference / "topol.top").read_text().split("[ system ]", maxsplit=1)[0]
    molecules = f"HCS         1\nSOL         {len(water)}\n"
    if pair_count:
        molecules += f"Na          {pair_count}\nCl          {pair_count}\n"
    (output / "topol.top").write_text(top + f"[ system ]\n{title}\n\n[ molecules ]\n" + molecules)
    copyfile(ROOT.parent / f"pure_water/cnt_{idx}_{idx}_periodic_8nm/honeycombstructure.itp", output / "honeycombstructure.itp")
    copyfile(reference / "spce.itp", output / "spce.itp")
    first_fluid = len(carbon) + 1
    last_water = len(carbon) + 3 * len(water)
    groups = {"System": (1, len(atom_lines)), "HCS": (1, len(carbon)),
              "Water": (first_fluid, last_water), "Water_Na_Cl": (first_fluid, len(atom_lines))}
    if pair_count:
        groups["Na"] = (last_water + 1, last_water + pair_count)
        groups["Cl"] = (last_water + pair_count + 1, len(atom_lines))
    with (output / "index.ndx").open("w") as handle:
        for name, (first, last) in groups.items():
            handle.write(f"[ {name} ]\n")
            for start in range(first, last + 1, 15):
                handle.write(" ".join(map(str, range(start, min(start + 15, last + 1)))) + "\n")

    (output / "EM").mkdir()
    copyfile(TEMPLATE / "EM/em.mdp", output / "EM/em.mdp")
    (output / "NVT_pme09").mkdir()
    nvt = (TEMPLATE / "NVT_pme09/nvt.mdp").read_text().splitlines(keepends=True)
    nvt[:2] = [f"; Reservoir-free CNT({idx},{idx}), {label} NaCl reservoir reference.\n",
               "; Fixed loading and volume, with the original solution force field.\n"]
    mdp = "".join(nvt).replace("HCS Water\n", "HCS Water_Na_Cl\n").replace("101008", str(seed))
    mdp = mdp.replace("nstxout-compressed   = 1000\n", "nstxout-compressed   = 1000\nnstvout              = 2\n")
    (output / "NVT_pme09/nvt.mdp").write_text(mdp)
    (output / "analyze.py").symlink_to("../analyze_cnt10_saltwater.py")


def build_system(label):
    reference = NPT_ROOT / f"cnt_{idx}_{idx}/NaCl_{label}_no_distance_seed{18 if idx==22 and label=='3M' else 17}"
    output = ROOT / f"cnt_{idx}_{idx}_NaCl_{label.replace('.', 'p')}_periodic_8nm"
    if output.exists():
        return
    w = reference_row(NPT_ROOT / "saltwater_water_C_D_ratios_300_500ns/saltwater_water_Cw_Dw_ratios_300_500ns.csv", label)
    s = reference_row(NPT_ROOT / "saltwater_ion_C_D_ratios_300_500ns/saltwater_Csalt_DNa_DCl_ratios_300_500ns.csv", label)
    carbon, box = build_wall(NPT_ROOT.parent/"CNT_NPT"/f"cnt_{idx}_{idx}",idx)
    radius = float(w["CNT_radius_nm"])
    volume = float(np.pi * radius ** 2 * box[2])
    count_per_molar = AVOGADRO_CONVERSION * volume
    c_water = float(w["Cw_CNT_M"])
    c_salt = float(s["Csalt_CNT_M"])
    water_count, pair_count = (round(value * count_per_molar) for value in (c_water, c_salt))
    seed = 10100*idx + 8 + round(1000 * float(label[:-1]))
    center = carbon[:, :2].mean(axis=0)
    samples = sample(reference, center, radius, pair_count)
    water, ions, times, clearance = pack(samples, water_count, pair_count, carbon, box, seed)
    if len(water) != water_count or any(len(group) != pair_count for group in ions):
        raise ValueError("The packed system does not match the fixed loading.")
    setup = {
        "reference": str(reference.relative_to(NPT_ROOT.parent)),
        "reference_analysis_window_ns": [300, 500],
        "nominal_reference_NaCl": label,
        "reference_Csalt_bulk_M": float(s["Csalt_bulk_M"]),
        "reference_Csalt_CNT_M": c_salt,
        "reference_Cw_CNT_M": c_water,
        "reference_Cw_bulk_M": float(w["Cw_bulk_M"]),
        "reference_C_ratio": float(w["Cw_CNT_over_Cw_bulk"]),
        "reference_Dz_1e-9_m2_s": float(w["Dz_water_CNT_1e-9_m2_per_s"]),
        "reference_bulk_Dxy_1e-9_m2_s": float(w["Dxy_water_bulk_1e-9_m2_per_s"]),
        "reference_D_ratio": float(w["Dz_CNT_over_Dxy_bulk"]),
        "reference_central_4nm_water_count": c_water * count_per_molar / 2,
        "reference_central_4nm_NaCl_equivalent_count": c_salt * count_per_molar / 2,
        "reference_ions": {name: {"C_CNT_M": float(s[f"C{name}_CNT_M"]),
                                  "C_bulk_M": float(s[f"C{name}_bulk_M"]),
                                  "Dxy_bulk_1e-9_m2_s": float(s[f"Dxy_{name}_bulk_1e-9_m2_per_s"])}
                           for name in ION_NAMES},
        "box_nm": box.tolist(),
        "geometric_volume_nm3": volume,
        "radius_nm_for_normalization": radius,
        "carbon_atoms": len(carbon),
        "water_molecules": water_count,
        "NaCl_pairs": pair_count,
        "initial_NaCl_CNT_M": pair_count / count_per_molar,
        "initial_snapshot_times_ps": times,
        "initial_min_inter_half_heavy_atom_distance_nm": clearance,
        "velocity_seed": seed,
    }
    with TemporaryDirectory(prefix=".cnt10_salt_", dir=ROOT) as temp:
        stage = Path(temp) / output.name
        stage.mkdir()
        write_inputs(stage, reference, label, carbon, water, ions, box, seed)
        (stage / "setup.json").write_text(json.dumps(setup, indent=2) + "\n")
        stage.rename(output)
    print(f"{label}: {water_count} water, {pair_count} NaCl pairs, min seam distance {clearance:.3f} nm",
          flush=True)


if __name__=='__main__':
    import traceback
    idx=int(sys.argv[1])
    assert idx in (12,22,30)
    for label in CONCENTRATIONS:
        try: build_system(label)
        except Exception: traceback.print_exc()
