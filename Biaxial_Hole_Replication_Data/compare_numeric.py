"""Generate the table and same-resolution FE comparison from verified runs."""
import csv
import json
from pathlib import Path
import numpy as np
from independent_q2 import Plate

root=Path(__file__).resolve().parent
bands=[(4,.5,"L4_a05","≈0.50"),(4,.7,"L4_a07","≈0.71"),
       (7,.5,"L7_a05","≈0.50"),(7,.7,"L7_a07","≈0.70")]


def read(p):
    return json.loads(p.read_text(encoding="utf8"))


def main():
    records=[]
    table=[]
    loaded=[]
    for L,alpha,key,source in bands:
        candidates=[(p,read(p)) for p in (root/"numerical").glob(f"verify_{key}_*.json")]
        candidates=[(p,r) for p,r in candidates if r["solver_converged"] and r["start_from_circle"]]
        if not candidates:
            raise ValueError(f"No completed from-circle IGA case for {key}")
        path,r=max(candidates,key=lambda item:item[1]["primal_unknowns"])
        finite_path=root/f"q2_final_{key}.json"
        fe=read(finite_path)
        if not fe["solver_success"]:
            raise ValueError(f"Independent finite element optimization failed for {key}")
        p_iga=r["iterates"][-1]["design"]
        assert abs(r["terminal_shape"]["axis_ratio_x_over_y"]-np.exp(2*sum(p_iga[::2])))<1e-9
        p_fe=fe["coefficient"]
        assert max(abs(a)/b for a,b in zip(p_iga,fe["coefficient_bounds"]))<1
        nr,nt=fe["mesh"]
        m=Plate(L,alpha,nr,nt//2)
        j0=m.solve(np.zeros(5))
        ci=float(m.solve(p_iga)/j0)
        cf=float(m.solve(p_fe)/j0)
        assert abs(j0-fe["initial_compliance"])<1e-10
        assert abs(cf-fe["final_compliance"]/j0)<1e-10
        rat=r["terminal_shape"]["axis_ratio_x_over_y"]
        fe_rat=fe["profile_axis_ratio"]
        assert abs(r["terminal_shape"]["area"]/(np.pi/4)-1)<1e-10
        bounds=[.65]+[.18]*4
        assert all(abs(a)<b for a,b in zip(p_fe,bounds))
        table.append([str(L),f"{alpha:.2f}",source,f"{rat:.4f}",f"{fe_rat:.4f}",f"{ci:.7f}",f"{cf:.7f}"])
        record=dict(key=key,L_over_D=L,alpha=alpha,IGA_axis_ratio=rat,FE_axis_ratio=fe_rat,
                    IGA_contour_C_over_C0=ci,FE_contour_C_over_C0=cf,
                    IGA_spans_per_chart=r["radial_angular_spans_per_chart"],FE_quarter_element_counts=fe["mesh"],
                    IGA_run=str(path.relative_to(root)),FE_run=finite_path.name,
                    area=r["terminal_shape"]["area"],asymptotic_axis_ratio=alpha,
                    IGA_beta=p_iga,FE_beta=p_fe)
        if L==7 and alpha==.5:
            (root/"figure_vectors.json").write_text(json.dumps({"IGA":p_iga,"FE":p_fe},indent=2)+"\n",encoding="utf8")
        loaded.append(r)
        records.append(record)
    a,_,c,d=records
    long_relative=100*max(abs(q["IGA_axis_ratio"]/q["alpha"]-1) for q in (c,d))
    deltas=[100*(1-q["IGA_contour_C_over_C0"]) for q in records]
    diff=max(abs(q["IGA_contour_C_over_C0"]-q["FE_contour_C_over_C0"]) for q in records)
    values=dict(r705=f"{c['IGA_axis_ratio']:.4f}",r707=f"{d['IGA_axis_ratio']:.4f}",
                r7err=f"{np.ceil(long_relative*10)/10:.1f}",
                r405=f"{a['IGA_axis_ratio']:.4f}",r405fe=f"{a['FE_axis_ratio']:.4f}",
                cdiff="10⁻⁶" if diff<1e-6 else f"{diff:.2g}",
                mindec=f"{min(deltas):.2f}",maxdec=f"{max(deltas):.2f}")
    assert diff<.0001
    out=dict(values=values,table=table,records=records)
    (root/"benchmark_summary.json").write_text(json.dumps(out,indent=2,ensure_ascii=False)+"\n",encoding="utf8")
    with (root/"same_resolution_compliance.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,list(records[0].keys()));w.writeheader();w.writerows(records)
    print("\n".join(str(row) for row in table))
    for r in loaded:
        error={k:min(j["absolute_error"] for j in v) for k,v in r["gradient_checks"].items()}
        print(r["length_over_diameter"],r["biaxial_stress_ratio"],r["radial_angular_spans_per_chart"],error)

if __name__=="__main__":main()
