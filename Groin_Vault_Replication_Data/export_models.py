"""Export comparison geometry using the same conforming FE grid as the 6,912-element evaluation."""
import os
for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import argparse
from pathlib import Path
import json
import numpy as np
import hawkins_independent as h

def export(root,out):
    out.mkdir(exist_ok=True,parents=True)
    for k in ('reference','4x3','mean_4x3','6x4','mean_6x4'):
        info=json.loads((root/f'fe_{k}.json').read_text(encoding='utf8'))
        pts,el,qs,pads=h.build_mesh(24,24,info['a_b'],1.3,'projected_x')
        assert len(el)==6912
        plan,area,shape=h.cell_measures(pts,el)
        peak=info['mesh_results']['24']['0.56']['max_von_mises']
        x=shape[peak['gauss_station_one_based']-1]@pts[el[peak['element_one_based']-1]-1]
        assert np.linalg.norm(peak['coordinate_mm']-x)<1.e-8
        cells=np.column_stack((np.full(len(el),4),el-1))
        rigid=np.all(np.isin(el,np.concatenate(list(pads.values()))),axis=1)
        with (out/(k+'.vtk')).open('w',encoding='ascii',newline='\n') as f:
            f.write(f'# vtk DataFile Version 3.0\nFixed prestrain {k} vault, dimensions in mm\nASCII\nDATASET POLYDATA\nPOINTS {len(pts)} double\n')
            np.savetxt(f,pts,fmt='%.14g')
            f.write(f'POLYGONS {len(el)} {5*len(el)}\n')
            np.savetxt(f,cells,fmt='%d')
            f.write(f'CELL_DATA {len(el)}\nSCALARS rigid_bearing int 1\nLOOKUP_TABLE default\n')
            np.savetxt(f,rigid.astype(int),fmt='%d')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--inputs',type=Path,default=Path('results'))
    p.add_argument('--out',type=Path,default=Path('models'))
    args=p.parse_args()
    export(args.inputs,args.out)
