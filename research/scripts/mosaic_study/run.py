"""T2 baseline: replay the archived uniform route; never fit the path to the score."""
import argparse
import ctypes as ct
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import rasterio
from affine import Affine
from scipy import ndimage, sparse
from scipy.sparse.csgraph import connected_components
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
DOCS = HERE.parents[1]
LABELS = ["Outside camera envelope", "Missing evidence", "Occluded",
          "Out of range", "Insufficient detail", "Excess blur",
          "Too few usable views", "Disconnected from best mosaic", "Best mosaic"]


def read(path):
    return json.loads(path.read_text())


class Terrain:
    def __init__(self, path, subdivision):
        with rasterio.open(path) as ds:
            self.z = ds.read(1).astype(float)
            self.target = ds.read(2).astype(bool)
            self.rect = ds.read(3).astype("uint8")
            self.affine, self.crs = ds.transform, ds.crs
        self.fine = self.affine * Affine.scale(1/subdivision)
        self.mask = self.target.repeat(subdivision, 0).repeat(subdivision, 1)
        iy, ix = np.indices(self.mask.shape)
        x, y = self.fine * (ix+.5, iy+.5)
        z, gx, gy = self.sample(x, y)
        normal = np.stack((-gx, -gy, np.ones_like(z)), axis=-1)
        normal /= np.linalg.norm(normal, axis=-1, keepdims=True)
        self.patch = np.concatenate((np.stack((x,y,z), axis=-1),normal), axis=-1)
        self.plan_area = abs(self.fine.a*self.fine.e)
        # Surface-area quadrature, only where a bilinear patch is actually supported.
        self.area = np.divide(self.plan_area,normal[:,:,2])

    def sample(self,x,y):
        a=self.affine
        u,v=(x-a.c)/a.a-.5,(y-a.f)/a.e-.5
        col,row=np.floor(u).astype(int),np.floor(v).astype(int)
        h,w=self.z.shape
        ok=(col>=0)&(row>=0)&(col<w-1)&(row<h-1)
        col,row=np.clip(col,0,w-2),np.clip(row,0,h-2)
        u,v=u-col,v-row
        z00,z01=self.z[row,col],self.z[row,col+1]
        z10,z11=self.z[row+1,col],self.z[row+1,col+1]
        ok &= self.rect[row,col].astype(bool)
        return [np.where(ok,result,np.nan) for result in (
            (1-v)*((1-u)*z00+u*z01)+v*((1-u)*z10+u*z11),
            ((1-v)*(z01-z00)+v*(z11-z10))/a.a,
            ((1-u)*(z10-z00)+u*(z11-z01))/a.e)]

    def neighborhood(self,x,y,r):
        col,row=~self.fine*(x,y)
        dx,dy=r/self.fine.a,r/abs(self.fine.e)
        h,w=self.mask.shape
        j,i=np.meshgrid(np.arange(max(0,int(np.floor(col-dx))), min(w,int(np.ceil(col+dx)))),
                        np.arange(max(0,int(np.floor(row-dy))), min(h,int(np.ceil(row+dy)))))
        ids=(i*w+j).ravel()
        pts=self.patch.reshape(-1,6)[ids]
        return ids[self.mask.ravel()[ids] & (np.hypot(pts[:,0]-x,pts[:,1]-y)<=r)]


def pose_at(times, schedule, stations, grid, standoff, mount):
    t=schedule["t"]
    i=np.clip(np.searchsorted(t,times,side="right")-1,0,len(t)-2)
    # An ideal pivot has two poses at one instant. Interpolate within the
    # selected interval, never across all the coincident-time yaw samples.
    width=t[i+1]-t[i]
    frac=np.clip(np.divide(times-t[i],width,out=np.zeros_like(times,dtype=float),where=width>0),0,1)
    def interp(v):
        return v[i]+frac*(v[i+1]-v[i])
    x,y=[interp(v) for v in schedule["xy"].T]
    h=interp(np.unwrap(stations["heading_rad"]))
    b=interp(schedule["pitch"])
    cb,sb=np.cos(b),np.sin(b)
    forward=np.column_stack((np.cos(h),np.sin(h),np.zeros_like(h)))
    starboard=np.column_stack((np.sin(h),-np.cos(h),np.zeros_like(h)))
    up=np.array([0.,0.,1.])
    axes=np.stack((cb[:,None]*forward+sb[:,None]*up,starboard,
                   sb[:,None]*forward-cb[:,None]*up),axis=2)
    # Recreate the parent route's virtual acoustic reference, not a new
    # camera-altitude trajectory. An unavailable parent segment stays unavailable.
    z=grid.sample(x+standoff*sb*np.cos(h), y+standoff*sb*np.sin(h))[0]+standoff*cb
    valid=schedule["supported"][i] & np.isfinite(grid.sample(x,y)[0]) & (times>=0) & (times<=t[-1])
    z=np.where(valid,z,np.nan)
    center=np.column_stack((x,y,z))+axes@np.array(mount["translation_m"]["value"])
    quat=mount["rotation_wxyz"]["value"]
    axes=axes@Rotation.from_quat([*quat[1:],quat[0]]).as_matrix()
    return np.column_stack((center,axes.transpose(0,2,1).reshape(-1,9))),i


def optical_clock(schedule, stations, grid, mission, instrument, params, states, phase, heading):
    hz=params["frame_rate_hz"]["value"]
    exposure=max(params["exposure_s"]["value"])
    triggers=np.arange(phase/hz,schedule["t"][-1],1/hz)
    strip=np.isin(stations["kind"],["survey","orbit"])
    runs=np.cumsum(strip & ~np.r_[False,strip[:-1]])
    normal=np.array([-np.sin(heading),np.cos(heading)])
    # A route can visit strips out of order. Determine physical neighbors
    # from their cross-track coordinates, never from their visit order.
    unique=np.unique(runs[strip])
    sorted_runs=sorted(unique,key=lambda r:np.mean(schedule["xy"][strip & (runs==r)]@normal))
    rank=np.full(len(stations),-1)
    for j,r in enumerate(sorted_runs):
        rank[strip & (runs==r)]=j
    poses,legs,clear=[],[],[]
    for offset in (0,-exposure/2,exposure/2):
        p,i=pose_at(triggers+offset,schedule,stations,grid,mission["survey"]["nominal_offset_m"],
                    instrument["lass_to_sensor"])
        poses.append(p)
        legs.append(schedule["acquisition_leg"][i] if "acquisition_leg" in schedule
                    else np.where(rank[i]==rank[i+1],rank[i],-1))
        clear.append((states[i]==3)&(states[i+1]==3))
    leg=np.where((legs[0]==legs[1])&(legs[0]==legs[2]),legs[0],-1)
    return np.ascontiguousarray(np.stack(poses,axis=1)),leg,np.logical_and.reduce(clear)


class Rays:
    def __init__(self, lib, grid):
        self.lib=ct.CDLL(str(lib))
        f=np.ctypeslib.ndpointer(np.float64,flags="C_CONTIGUOUS")
        b=np.ctypeslib.ndpointer(np.uint8,flags="C_CONTIGUOUS")
        self.lib.make_grid.argtypes=[ct.c_int,ct.c_int,f,f,b]
        self.lib.make_grid.restype=ct.c_void_p
        self.lib.observe.argtypes=[ct.c_void_p,f,f,ct.c_int,f,b]
        self.lib.observe.restype=None
        self.lib.free_grid.argtypes=[ct.c_void_p]
        self.lib.free_grid.restype=None
        a=grid.affine
        self.ptr=self.lib.make_grid(*grid.z.shape,np.array([a.c,a.f,a.a,a.e]),grid.z,grid.rect)

    def observe(self,poses,k,patches):
        out=np.zeros(len(patches),dtype="uint8")
        self.lib.observe(self.ptr,poses,k,len(out),patches,out)
        return out


def build_mosaic(footprints, leg, frame_ok, weights, cfg, audit=None, feature=None, region_ids=None):
    """Choose ONE component by supported area, not by number of images."""
    usable=np.asarray(footprints.sum(axis=1)).ravel()>0
    frames=np.flatnonzero(frame_ok & usable)
    counts=np.zeros(footprints.shape[1],dtype=int)
    best=np.zeros_like(counts,dtype=bool)
    masks=feature if isinstance(feature,dict) else ({"best_single_component_feature_fraction":feature} if feature is not None else {})
    denominators={key:float(mask.sum()) for key,mask in masks.items()}
    if region_ids is not None:
        # Count plan-view patches where one component supports the product.
        # A region may prefer a different component than the AOI as a whole.
        maxima=np.zeros(int(region_ids.max())+1,dtype=int)
        audit["region_max_patches"]=maxima.tolist()
    if audit is not None:
        audit.update({key:0. for key in masks})
    if not len(frames):
        return counts,best,dict(components=0,along_links=0,cross_links=0,max_adjacent_strip_overlap=0.)
    F=footprints[frames]
    weighted=F.multiply(weights).tocsr()
    area=np.asarray(weighted.sum(axis=1)).ravel()
    shared=sparse.triu(weighted@F.T,k=1).tocoo()
    a,b=frames[shared.row],frames[shared.col]
    along=(leg[a]==leg[b]) & (b==a+1)
    spatial=cfg.get("spatial_cross_pass",False)
    cross=(leg[a]!=leg[b]) if spatial else (np.abs(leg[a]-leg[b])==1)
    ratio=shared.data/np.maximum(area[shared.row],area[shared.col])
    ea=along & (ratio>=cfg["minimum_along_strip_overlap"])
    ec=cross & (ratio>=cfg["minimum_across_strip_overlap"])
    if audit is not None and not spatial:
        # Use physical cross-track order, irrespective of when the vehicle
        # visited each lane. Include neighboring pairs with zero shared area.
        low=np.minimum(leg[a],leg[b])
        audit["adjacent_pairs"]=[
            dict(strip_low=int(lane),strip_high=int(lane+1),
                 max_overlap=float(ratio[cross & (low==lane)].max(initial=0)),
                 accepted_pairs=int(np.sum(ec & (low==lane))))
            for lane in range(int(leg.max()))]
    take=ea|ec
    graph=sparse.coo_matrix((np.ones(take.sum()),(shared.row[take],shared.col[take])),shape=(F.shape[0],)*2)
    nc,groups=connected_components(graph,directed=False)
    counts=np.asarray(F.sum(axis=0)).ravel()
    best_area=0.
    for group in range(nc):
        ix=np.flatnonzero(groups==group)
        if len(ix)<cfg["minimum_images_per_patch_in_one_component"]:
            continue
        cols,n=np.unique(F[ix].indices,return_counts=True)
        cols=cols[n>=cfg["minimum_images_per_patch_in_one_component"]]
        if region_ids is not None:
            ids=region_ids[cols]
            maxima=np.maximum(maxima,np.bincount(ids[ids>=0],minlength=len(maxima)))
        if audit is not None:
            # Same links, same weights and full-field footprints. Only the
            # reporting denominator changes when asking about the feature itself.
            for key,mask in masks.items():
                audit[key]=max(audit[key],float(mask[cols].sum()/denominators[key]))
        size=weights[cols].sum()
        if size>best_area:
            best.fill(False)
            best[cols]=True
            best_area=size
    if region_ids is not None: audit["region_max_patches"]=maxima.tolist()
    return counts,best,dict(components=int(nc),along_links=int(ea.sum()),cross_links=int(ec.sum()),
                            max_adjacent_strip_overlap=float(ratio[cross].max(initial=0)))


def evaluate(grid,poses,leg,clear,k,rays,cfg,overlap_sensitivity=(),feature=None,region_ids=None):
    n=grid.mask.size
    counts=np.zeros((7,n),dtype=np.int32)
    unknown_frame=np.zeros(n,dtype=bool)
    indices=[]; indptr=[0]
    finite=np.isfinite(poses).all(axis=(1,2))
    for f in range(len(poses)):
        observed=np.empty(0,dtype=int)
        if leg[f]>=0:
            origin=poses[f,0,:2]
            ids=grid.neighborhood(*origin,k[7])
            if finite[f]:
                code=rays.observe(poses[f],k,grid.patch.reshape(-1,6)[ids])
                counts[code,ids]+=1
                observed=ids[code==6]
            else:
                unknown_frame[ids]=True
        indices.append(observed)
        indptr.append(indptr[-1]+len(observed))
    cols=np.concatenate(indices) if indices else np.empty(0,dtype=int)
    F=sparse.csr_matrix((np.ones(len(cols),dtype="float64"),cols,np.array(indptr)),shape=(len(poses),n))
    area=np.nan_to_num(grid.area.ravel())
    audit={}
    full,best,graph=build_mosaic(F,leg,finite,area,cfg,audit,feature)
    local={} if region_ids is not None else None
    _,bounded,bounded_graph=build_mosaic(F,leg,finite & clear,area,cfg,local,region_ids=region_ids)
    # Best evidence over all exposures, with positive observations preferred.
    # If a missing pose/ray could change an otherwise negative conclusion,
    # retain that uncertainty as an independent layer.
    reason=np.zeros(n,dtype="uint8")
    for stage,label in [(3,3),(2,2),(4,4),(5,5),(6,6)]:
        reason[counts[stage]>0]=label
    unresolved=unknown_frame | (counts[1]>0) | ~np.isfinite(grid.patch[:,:,2].ravel())
    reason[unresolved & (reason<=3)]=1
    reason[full>=cfg["minimum_images_per_patch_in_one_component"]]=7
    reason[best]=8
    mask=grid.mask.ravel()
    reason[~mask]=255
    layers=dict(reason=reason, usable_views=full, clearance_mosaic=bounded, possible_unknown=unresolved,
                occlusion_witness=counts[2]>0, visible=counts[4:].sum(axis=0)>0, best_mosaic=best)
    gaps,ng=ndimage.label((mask & ~best).reshape(grid.mask.shape),structure=np.ones((3,3)))
    largest=int(np.bincount(gaps.ravel())[1:].max()) if ng else 0
    metrics=dict(exposures_total=len(poses),survey_exposures=int((leg>=0).sum()),
                 unsupported_survey_exposures=int(((leg>=0)&~finite).sum()),
                 usable_images=int(np.count_nonzero(np.diff(indptr))),**graph,bounded_components=bounded_graph["components"],
                 target_plan_area_m2=float(mask.sum()*grid.plan_area),
                 represented_terrain_fraction=float(np.isfinite(grid.area.ravel()[mask]).mean()),
                 best_plan_fraction=float(best.sum()/mask.sum()), bounded_plan_fraction=float(bounded.sum()/mask.sum()),
                 pooled_plan_fraction=float((full[mask]>=cfg["minimum_images_per_patch_in_one_component"]).mean()),
                 largest_gap_plan_area_m2=largest*grid.plan_area,
                 best_represented_surface_m2=float(area[best].sum()),
                 reason_counts={name:int(np.sum(reason==j)) for j,name in enumerate(LABELS)})
    metrics.update(audit)
    if local is not None:
        metrics["bounded_local_component_m2"]=(np.array(local["region_max_patches"])*grid.plan_area).tolist()
    if overlap_sensitivity:
        # Change the acceptance test only, not poses, footprints or time.
        metrics["overlap_sensitivity"]=[]
        for threshold in overlap_sensitivity:
            screen=dict(cfg,minimum_across_strip_overlap=threshold)
            _,alternative,g=build_mosaic(F,leg,finite,area,screen)
            metrics["overlap_sensitivity"].append(dict(across_min=threshold,
                best_plan_fraction=float(alternative.sum()/mask.sum()),cross_links=g["cross_links"]))
    return {k:v.reshape(grid.mask.shape) for k,v in layers.items()},metrics


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--planner",type=Path,default=Path.home()/"cpp_projects/seafloor_planner")
    parser.add_argument("--out",type=Path,default=DOCS/"results/case1_t2_uniform")
    parser.add_argument("--route-study",type=Path,help="Use the route, stations, clock and hull states from prepare_spacing.py")
    parser.add_argument("--spatial-cross-pass",action="store_true",
                        help="Test overlap for any two distinct survey passes sharing usable terrain, irrespective of heading.")
    parser.add_argument("--case1-core",action="store_true",help="Also report the best single component on the selected boulder.")
    parser.add_argument("--terrain-study",type=Path,help="Prepared alternative screen_grid.tif and regions directory; requires --route-study")
    parser.add_argument("--comparison-regions",type=Path,help="Also score the boulder on a second, aligned footprint")
    parser.add_argument("--planning-labels",type=Path,help="Report local mosaic areas from clearance-bounded camera poses per planning label")
    parser.add_argument("--ideal-pivots",action="store_true",help="Use prepared zero-yaw-time, constant-moving-speed lower bound")
    parser.add_argument("--overlap-sensitivity",type=float,nargs="+",default=[],metavar="FRACTION")
    parser.add_argument("--subdivision",type=int,choices=[1,2,4,8],default=4)
    parser.add_argument("--phase",type=float,default=0,help="Trigger offset as fraction of frame interval [0,1)")
    args=parser.parse_args()
    if args.route_study and args.out.resolve()==(DOCS/"results/case1_t2_uniform").resolve():
        parser.error("Specify a separate --out for an alternative route")
    if not 0<=args.phase<1: parser.error("phase must be in [0,1)")
    if any(not 0<q<=1 for q in args.overlap_sensitivity): parser.error("overlap must be in (0,1]")
    if args.terrain_study and not args.route_study: parser.error("Alternative terrain requires its own prepared route")
    if args.comparison_regions and not args.case1_core: parser.error("Comparison mask requires --case1-core")
    src=args.terrain_study or DOCS/"results/case1_simplified_t1_global"
    pilot=DOCS/"results/case1_timed_speed_pilot"
    payload=args.planner/"config/shared/equipment/payloads/lass_rov.json"
    inst=next(i for i in read(payload)["instruments"] if i["id"]=="camera_left" and i["enabled"])
    header=args.planner/"acquisition/include/offline/acoustic.hpp"
    native=args.planner/"acquisition/src/ray_surface.cpp"
    files=dict(task=DOCS/"missions/t2_rov_lass.study.json", mission=DOCS/"missions/case1_t1_rov_lass_exterior.json",
               grid=src/"screen_grid.tif",stations=src/"step_0.125/stations.csv",route=src/"route/global_route.json",
               clock=pilot/"uniform_fast_schedule.npz",clearance=pilot/"credit_boxes/uniform_fast_state.npz",
               payload=payload,camera=(payload.parent/inst["sensor_file"]).resolve(),header=header,native=native,
               evaluator=Path(__file__).resolve(), optics=HERE/"pinhole.cpp")
    if args.route_study:
        folder=args.route_study.resolve()
        files.update(route=folder/"route/global_route.json",stations=folder/"stations.csv",
                     clock=folder/"clock.npz",clearance=folder/"clearance.npz",preparation=folder/"preparation.json")
        preparation=read(files["preparation"])["sources"]
        for key in ("grid","mission","route","stations","clock","clearance"):
            path=files[key].resolve()
            if preparation[str(path)]!=hashlib.sha256(path.read_bytes()).hexdigest():
                raise ValueError(f"{key} differs from the prepared route inputs")
    args.out.mkdir(parents=True,exist_ok=True)
    task=read(files["task"]); cfg=dict(task["geometric_screen"],spatial_cross_pass=args.spatial_cross_pass)
    model=next(m["parameters"] for m in read(files["camera"])["modes"] if m["id"]==inst["default_mode"])
    k=np.array([*model["intrinsics_fx_fy_cx_cy_px"]["value"],*model["image_size_px"]["value"],
                *model["usable_range_m"]["value"],task["product"]["minimum_feature_width_m"]/cfg["pixels_across_feature"],
                cfg["maximum_motion_blur_px"]])
    grid=Terrain(files["grid"],args.subdivision)
    region_ids=None
    if args.planning_labels:
        files["planning_labels"]=args.planning_labels
        with rasterio.open(args.planning_labels) as ds:
            if (ds.shape,ds.transform,ds.crs)!=(grid.target.shape,grid.affine,grid.crs):
                raise ValueError("Planning labels do not match the evaluation grid")
            labels=ds.read(1).astype(int)
        region_ids=np.where(grid.target,labels,-1).repeat(args.subdivision,0).repeat(args.subdivision,1).ravel()
    feature=None
    def read_core(folder,prefix):
        knolls,cells_file,labels=[folder/n for n in ("knoll_candidates.csv","knoll_cells.csv","planning_labels.tif")]
        files.update({prefix+k:v for k,v in zip(("knolls","cells","labels"),(knolls,cells_file,labels))})
        candidates=np.genfromtxt(knolls,names=True,delimiter=",",dtype=None,encoding="utf8")
        selected=candidates["id"][candidates["status"]=="selected"]
        if len(selected)!=1:
            raise ValueError("Case 1 study needs exactly one selected feature")
        with rasterio.open(labels) as ds:
            if ds.shape!=grid.target.shape or ds.crs!=grid.crs or ds.transform!=grid.affine:
                raise ValueError("Feature labels and evaluation grid are not aligned")
        cells=np.genfromtxt(cells_file,names=True,delimiter=",",dtype=None,encoding="utf8")
        core=cells[(cells["id"]==selected[0]) & (cells["layer"]=="core")]
        mask=np.zeros_like(grid.target)
        mask[core["row"],core["col"]]=True
        feature=(grid.mask & mask.repeat(args.subdivision,0).repeat(args.subdivision,1)).ravel()
        if not feature.any():
            raise ValueError("Empty feature in target")
        return feature
    if args.case1_core:
        feature=read_core(src/"regions","")
        if args.comparison_regions:
            feature=dict(best_single_component_feature_fraction=feature,
                         comparison_core_fraction=read_core(args.comparison_regions,"comparison_"))
    stations=np.genfromtxt(files["stations"],names=True,delimiter=",",dtype=None,encoding="utf8")
    with np.load(files["clock"]) as saved: schedule=dict(saved)
    if args.ideal_pivots:
        if "ideal_t" not in schedule:
            raise ValueError("This mission has no ideal pivot clock")
        schedule["t"]=schedule["ideal_t"]
    if not np.allclose(schedule["xy"],np.column_stack((stations["east_m"],stations["north_m"])),rtol=0,atol=1e-7):
        raise ValueError("Archived clock and stations disagree")
    with np.load(files["clearance"]) as saved: states=saved["state"]
    heading=np.deg2rad(read(files["route"])["configuration"]["survey_heading_ccw_from_east_deg"])
    poses,leg,clear=optical_clock(schedule,stations,grid,read(files["mission"]),inst,model,states,args.phase,heading)
    with tempfile.TemporaryDirectory() as tmp:
        lib=Path(tmp)/"optics.so"
        subprocess.run(["c++","-std=c++17","-O3","-shared","-fPIC","-I"+str(header.parents[1]),
                        str(HERE/"pinhole.cpp"),str(native),"-o",str(lib)],check=True)
        rays=Rays(lib,grid)
        try: layers,metrics=evaluate(grid,poses,leg,clear,k,rays,cfg,args.overlap_sensitivity,feature,region_ids)
        finally: rays.lib.free_grid(rays.ptr)
    metrics.update(subdivision=args.subdivision,phase=args.phase,spatial_cross_pass=args.spatial_cross_pass,ideal_pivots=args.ideal_pivots,modeled_seconds=float(schedule["t"][-1]),
                   inputs={name:dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for name,p in files.items()})
    (args.out/"score.json").write_text(json.dumps(metrics,indent=2,allow_nan=False)+"\n")
    with rasterio.open(args.out/"diagnostics.tif","w",driver="GTiff",height=grid.mask.shape[0],
                       width=grid.mask.shape[1],count=len(layers),dtype="int16",nodata=-1,
                       crs=grid.crs,transform=grid.fine,compress="deflate") as ds:
        for band,(name,array) in enumerate(layers.items(),1):
            raster=np.asarray(array,dtype="int16").copy()
            raster[~grid.mask]=-1  # Set after the cast; uint8 would store 255.
            ds.write(raster,band); ds.set_band_description(band,name)
    print(json.dumps({key:value for key,value in metrics.items() if key not in ("inputs","adjacent_pairs")},indent=2))


if __name__=="__main__":
    main()
