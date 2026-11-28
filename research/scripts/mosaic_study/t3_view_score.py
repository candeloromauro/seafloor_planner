"""Predicted multi-view support on the represented boulder surface, not reconstructed accuracy."""
import argparse
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree
from run import HERE, Rays, Terrain, optical_clock, read
from t3_local_paths import CFG, MISSION, OUT, PLANNER, SURFACE, T2, core, digest, save_json

FACES=("top","north","east","south","west")


def face_labels(xyz,summit,cap_z):
    east,north=(xyz[:,:2]-summit).T
    azimuth=np.arctan2(east,north)
    return np.where(xyz[:,2]>=cap_z,0,1+(np.floor((azimuth+np.pi/4)/(np.pi/2)).astype(int)%4))


def pair_angle(point,centers,max_angle):
    """Largest available separation below the upper limit (not the overall maximum)."""
    if len(centers)<2:return 0.
    u=centers-point
    u=u/np.linalg.norm(u,axis=1)[:,None]
    cosines=(u@u.T)[np.triu_indices(len(u),1)]
    admissible=cosines[cosines>=np.cos(np.radians(max_angle))-1e-12]
    return np.degrees(np.arccos(np.clip(admissible.min(),-1,1))) if admissible.size else 0.


def acquire(r,phase,grid,patch,tree,rays,cams,cfg):
    task=read(T2);m=read(MISSION); centers=[];clear=[];hits=[];indptr=[0]
    for inst,model in cams:
        stations=np.rec.fromarrays([np.r_[r["kind"],r["kind"][-1:]],r["heading"]],
                                   names=["kind","heading_rad"])
        poses,leg,bounded=optical_clock(r,stations,grid,m,inst,model,r["state"],phase,0.)
        k=np.array([*model["intrinsics_fx_fy_cx_cy_px"]["value"],*model["image_size_px"]["value"],
                    *model["usable_range_m"]["value"],task["product"]["minimum_feature_width_m"]/
                    task["geometric_screen"]["pixels_across_feature"],task["geometric_screen"]["maximum_motion_blur_px"]])
        for i in np.flatnonzero((leg>=0)&np.isfinite(poses).all(axis=(1,2))):
            camera=poses[i,0,:3]; ids=np.array(tree.query_ball_point(camera,k[7]),dtype=int)
            if not len(ids):continue
            vec=camera-patch[ids,:3]
            cosine=np.einsum("ij,ij->i",vec,patch[ids,3:])/np.linalg.norm(vec,axis=1)
            ids=ids[cosine>=np.cos(np.radians(cfg["max_off_normal_incidence_deg"]))]
            if not len(ids):continue
            usable=ids[rays.observe(poses[i],k,np.ascontiguousarray(patch[ids]))==6]
            if len(usable):
                hits.append(usable);indptr.append(indptr[-1]+len(usable));centers.append(camera)
                clear.append(bounded[i])
    h=np.concatenate(hits) if hits else np.array([],int)
    obs=sparse.csr_matrix((np.ones(len(h),bool),h,indptr),shape=(len(centers),len(patch))).tocsc()
    centers=np.array(centers).reshape(-1,3);clear=np.asarray(clear,bool)
    angles=np.zeros((2,len(patch)))
    for i in np.flatnonzero(np.diff(obs.indptr)>=2):
        ids=obs.indices[obs.indptr[i]:obs.indptr[i+1]]
        for j,frames in enumerate((ids,ids[clear[ids]])):
            angles[j,i]=pair_angle(patch[i,:3],centers[frames],cfg["view_pair_deg"][1])
    return angles


def main(out):
    manifest=read(out/"routes.json");cfg=read(CFG);sub=cfg["subdivision"]
    grid=Terrain(SURFACE/"screen_grid.tif",sub)
    mask,seed=core(SURFACE/"regions",grid.z.shape);mask=mask.repeat(sub,0).repeat(sub,1)
    patch=grid.patch[mask];weight=grid.area[mask]
    if not np.isfinite(patch).all() or not np.all(np.isfinite(weight)&(weight>0)):
        raise ValueError("Local surface is incomplete; do not silently redefine its denominator")
    faces=face_labels(patch[:,:3],manifest["summit_xy"],seed.base_m+cfg["cap_fraction_of_height"]*seed.height_m)
    areas=np.bincount(faces,weights=weight,minlength=5)
    if not (areas>0).all():raise ValueError("Empty required face")
    tree=cKDTree(patch[:,:3]);rows=[]
    payload=PLANNER/"config/shared/equipment/payloads/lass_rov.json";cams=[]
    hdr=PLANNER/"acquisition/include/offline/acoustic.hpp";cpp=PLANNER/"acquisition/src/ray_surface.cpp"
    inputs=[T2,CFG,MISSION,payload,hdr,cpp,HERE/"pinhole.cpp",HERE/"run.py",Path(__file__),out/"routes.json"]
    for inst in read(payload)["instruments"]:
        if inst["id"] in ("camera_left","camera_right") and inst["enabled"]:
            file=(payload.parent/inst["sensor_file"]).resolve();inputs.append(file)
            model=next(m["parameters"] for m in read(file)["modes"] if m["id"]==inst["default_mode"])
            cams.append((inst,model))
    if len(cams)!=2:raise ValueError("Study expects both nominal cameras")
    with tempfile.TemporaryDirectory() as tmp:
        lib=Path(tmp)/"rays.so"
        subprocess.run(["c++","-O3","-shared","-fPIC","-std=c++17","-I"+str(hdr.parents[1]),
                         str(HERE/"pinhole.cpp"),str(cpp),"-o",str(lib)],check=True)
        rays=Rays(lib,grid)
        try:
            for name,details in manifest["routes"].items():
                file=out/name/"path.npz";inputs.append(file)
                with np.load(file) as data:r=dict(data)
                for phase in cfg["frame_phases"]:
                    angles=acquire(r,phase,grid,patch,tree,rays,cams,cfg)
                    np.savez_compressed(out/name/f"phase_{int(100*phase):02d}.npz",angles_deg=angles)
                    for j,mode in enumerate(("nominal","clearance_screened")):
                        for threshold in [cfg["view_pair_deg"][0],*cfg["sensitivity_min_pair_deg"]]:
                            ok=angles[j]>=threshold
                            per=100*np.bincount(faces[ok],weights=weight[ok],minlength=5)/areas
                            rows.append(dict(pattern=name,phase=phase,mode=mode,min_pair_deg=threshold,
                                surface_pct=100*weight[ok].sum()/weight.sum(),worst_face_pct=per.min(),
                                worst_face=FACES[np.argmin(per)],**dict(zip(FACES,per)),**details))
                print("T3 scored",name,flush=True)
        finally:rays.lib.free_grid(rays.ptr)
    df=pd.DataFrame(rows);df.to_csv(out/"face_scores.csv",index=False,float_format="%.6f")
    cal=df[(df.phase==0)&(df.min_pair_deg==cfg["view_pair_deg"][0])&df.pattern.str.startswith("strips_")]
    winners={m:g.sort_values(["worst_face_pct","surface_pct","distance_m"],ascending=[False,False,True]).iloc[0].pattern
             for m,g in cal.groupby("mode")}
    save_json(out/"scoring.json",dict(strip_winners_at_phase_zero=winners,
        primary="Maximize the least-covered required face, then total qualified surface; compare on other phases.",
        face_areas_m2=dict(zip(FACES,areas)),surface_m2=weight.sum(),
        sources={str(p.resolve()):digest(p) for p in inputs}))
    np.savez_compressed(out/"target.npz",index=np.argwhere(mask),xy=patch[:,:2],z=patch[:,2],face=faces,area_m2=weight)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,default=OUT)
    main(p.parse_args().out.resolve())
