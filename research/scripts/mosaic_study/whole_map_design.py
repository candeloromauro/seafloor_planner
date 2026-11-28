"""Select regional bearings, dissolve agreeing neighbors, and connect the clipped surveys."""
from types import SimpleNamespace

import numpy as np
import rasterio
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix
from shapely.geometry import LineString, mapping, shape
from shapely.ops import unary_union

from original_case1 import target
from pivot_routes import distance, read, save_json, straight
from prepare_pivots import prepare
from regional_case1 import components, mask_polygon
from whole_map_study import PLANNER, PROFILE, SURFACE, mission, native_global


def choose_headings(gain,edges,fixed,price):
    """Binary assignment per region, charging each unlike shared boundary once."""
    n,k=gain.shape
    count=n*k+len(edges)
    A=lil_matrix((n+len(edges)*k,count))
    lo=np.full(A.shape[0],-np.inf);hi=np.zeros(A.shape[0])
    low=np.zeros(count);high=np.ones(count)
    low[fixed]=1  # First row: the unclassified remainder must keep the global heading.
    for i in range(n):
        A[i,i*k:(i+1)*k]=1;lo[i]=hi[i]=1
    for e,(i,j,length) in enumerate(edges):
        for a in range(k):
            r=n+e*k+a
            A[r,i*k+a],A[r,j*k+a],A[r,n*k+e]=1,-1,-1
    cost=np.r_[-gain.ravel(),[price*e[2] for e in edges]]
    fit=milp(cost,integrality=np.r_[np.ones(n*k),np.zeros(len(edges))],
             bounds=Bounds(low,high),constraints=LinearConstraint(A.tocsr(),lo,hi),
             options={"mip_rel_gap":0.})
    if not fit.success: raise RuntimeError(fit.message)
    return np.argmax(fit.x[:n*k].reshape(n,k),axis=1)


def polygons(geom):
    if geom.geom_type=="Polygon" and geom.area>1e-8: yield geom
    elif hasattr(geom,"geoms"):
        for child in geom.geoms: yield from polygons(child)


def clipped_strokes(line,zone,exclude=None):
    """Dissolve touching collinear intersections, preserving true gaps and direction."""
    origin,end=np.asarray(line.coords)
    axis=(end-origin)/line.length
    cut=line.intersection(zone)
    if exclude is not None:cut=cut.difference(exclude)
    ranges=sorted(tuple(sorted((v-origin)@axis)) for v in components(cut))
    joined=[]
    for a,b in ranges:
        if joined and a<=joined[-1][1]+1e-8:
            joined[-1][1]=max(joined[-1][1],b)
        else: joined.append([a,b])
    return [origin+np.outer(interval,axis) for interval in joined]


def sequence_blocks(blocks,gate):
    """Nearest entry, then reverse sub-tours if doing so shortens the two exterior links."""
    ends=np.array([[b[2][0][0],b[2][-1][-1]] for b in blocks])
    todo=set(range(len(blocks)));order=[];pos=gate
    while todo:
        _,i,rev=min((distance(pos,ends[i,r]),i,r) for i in todo for r in (0,1))
        order.append((i,rev));pos=ends[i,1-rev];todo.remove(i)
    for iteration in range(10):
        entry=np.array([ends[i,r] for i,r in order]);exit=np.array([ends[i,1-r] for i,r in order])
        prev=np.vstack([gate,exit[:-1]]);after=np.vstack([entry[1:],gate])
        def lengths(v):return np.linalg.norm(v,axis=-1)
        # Reversing both order and direction preserves all internal connector lengths.
        delta=(lengths(prev[:,None]-exit[None,:])+lengths(entry[:,None]-after[None,:])
               -lengths(prev-entry)[:,None]-lengths(exit-after)[None,:])
        delta[np.tril_indices(len(order),-1)]=np.inf
        i,j=np.unravel_index(np.argmin(delta),delta.shape)
        if delta[i,j]>=-1e-8:break
        order[i:j+1]=[(k,1-r) for k,r in reversed(order[i:j+1])]
    return order


def plan_blocks(root,area,zones,heading_source,gate,spacing,exclusive=False):
    """Keep the native 2 m lane lattice for each heading; cut at each zone boundary."""
    from src.coverage_proxy_comparison import TrackSegment
    from src.continuous_coverage_route import partition_sweep_blocks
    blocks=[];records=[];previous=None
    for zid,(bearing,zone) in enumerate(zones,1):
        source=read(mission(root,heading_source[bearing])/"route/global_route.json")
        paths=[]
        for p in source["pieces"]:
            if p["kind"]!="survey": continue
            c=p["curve"]; line=LineString([c["start"],c["end"]])
            for v in clipped_strokes(line,zone,previous):
                if not zone.buffer(1e-7).covers(LineString(v)): raise ValueError("Survey leaves zone")
                paths.append(TrackSegment(zid,zid,(90-bearing)%180,spacing,tuple(map(tuple,v))))
        groups={}
        for p in partition_sweep_blocks(paths)[0]:
            groups.setdefault(p.pattern_id,[]).append(np.asarray(p.points))
        for lines in groups.values(): blocks.append((zid,len(blocks)+1,lines))
        records.append(dict(zone=zid,bearing=int(bearing),area_m2=zone.area,strips=len(paths)))
        if exclusive:previous=zone if previous is None else previous.union(zone)
    # A non-imaging transit may cross other owners. Imaging never bridges them.
    pieces=[];last=gate
    def link(to,kind):
        nonlocal last
        if distance(last,to)>1e-8: pieces.append(straight(last,to,kind))
        last=to
    for i,reverse in sequence_blocks(blocks,gate):
        zid,bid,lines=blocks[i]
        for v in (lines[::-1] if reverse else lines):
            a,b=v[::-1] if reverse else v
            link(a,"transfer"); pieces.append(straight(a,b,"survey",zid,bid));last=b
    link(gate,"return")
    return pieces,records


def design(root,cfg,variant,width):
    phase=f"phase_{int(cfg['design_phase']*100):02d}"
    names=[f"global_{b:03d}" for b in cfg["bearings_deg"]]+["global_090_prior"]
    scores={n:read(root/n/phase/"score.json") for n in names}
    def rank(n):
        s=scores[n]
        return s["bounded_plan_fraction"],s["best_plan_fraction"],-s["modeled_seconds"]
    timely=[n for n in names if scores[n]["modeled_seconds"]<=cfg["mission_budget_h"]*3600]
    winner=max(timely,key=rank); fixed=int(winner.split("_")[1])
    # Compare like with like: when a bearing has two tested orders, use one
    # order throughout that bearing's local score map, not the best in each cell.
    bearings=sorted({int(n.split("_")[1]) for n in timely})
    source={b:max((n for n in timely if int(n.split("_")[1])==b),key=rank) for b in bearings}
    folder=root/variant;folder.mkdir(exist_ok=True)
    g=native_global(folder,fixed);area=target(g)
    c=g["configuration"];spacing=c["survey_spacing_m"];gate=np.array([c["gate_east_m"],c["gate_north_m"]])
    with rasterio.open(SURFACE/"regions/planning_labels.tif") as ds:
        labels=ds.read(1)
        regions={int(i):mask_polygon(labels==i,ds.transform).intersection(area) for i in np.unique(labels) if i>0}
    regions[0]=area.difference(unary_union(list(regions.values())))
    ids=sorted(regions)
    edges=[]
    for j,r in enumerate(ids):
        for i,t in enumerate(ids[:j]):
            length=regions[r].boundary.intersection(regions[t].boundary).length
            if length>1e-6: edges.append((i,j,length))
    gain=np.array([[scores[source[b]]["bounded_local_component_m2"][i] for b in bearings] for i in ids])
    price=spacing*width
    assignment=choose_headings(gain,edges,bearings.index(fixed),price)
    heading={r:bearings[a] for r,a in zip(ids,assignment)}
    zones=[(b,p) for b in sorted(set(heading.values())) for p in polygons(unary_union(
             [regions[r] for r in ids if heading[r]==b]))]
    union=unary_union([p for b,p in zones])
    if area.symmetric_difference(union).area>1e-5 or abs(sum(p.area for b,p in zones)-area.area)>1e-5:
        raise ValueError("Zone partition overlaps or misses the target")
    path=folder/"design.json"
    pieces,records=plan_blocks(root,area,zones,source,gate,spacing)
    allowed=area.buffer(c["maneuver_buffer_m"],quad_segs=32).buffer(1e-7)
    for p in pieces:
        if not allowed.covers(LineString([p.curve.start,p.curve.end])):
            raise ValueError("Connector outside permitted maneuver area")
    changed=[r for r in ids if heading[r]!=fixed]
    seam=sum(length for i,j,length in edges if assignment[i]!=assignment[j])
    stats=dict(uniform=winner,uniform_bearing=fixed,changed_labels=changed,
               changed_area_pct=100*sum(regions[r].area for r in changed)/area.area,
               heading_by_label=heading,source_by_bearing=source,zone_count=len(zones),zones=records,
               region_ids=ids,bearings=bearings,bounded_local_area_by_heading_m2=gain.tolist(),
               predicted_local_gain_m2=float(gain[np.arange(len(ids)),assignment].sum()-gain[:,bearings.index(fixed)].sum()),
               new_boundary_m=seam,boundary_charge_m2=price*seam,
               seam_width_in_spacings=width,protocol=str(PROFILE),source_grid=str(SURFACE/"screen_grid.tif"))
    save_json(path,stats)
    if variant=="regional":save_json(root/"selection.json",stats)
    save_json(folder/"zones.json",dict(metric_crs=c["metric_crs"],zones=[
        dict(**v,geometry=mapping(z)) for v,(_,z) in zip(records,zones)]))
    if not changed:
        # Do not reorder, clip endpoints or shift camera triggers in a null design.
        save_json(folder/"alias.json",dict(same_as=winner,reason="All headings are unchanged"))
        return
    if not (mission(root,variant)/"preparation.json").exists():
        prepare("route",folder,SimpleNamespace(planner=PLANNER),g,surface=SURFACE,
                route_builder=lambda name,route:(pieces,area,path))


def split_control(root):
    """Hold the light regional boundaries fixed but restore the uniform strip inventory."""
    folder=root/"split_control";folder.mkdir(exist_ok=True)
    if (mission(root,"split_control")/"preparation.json").exists(): return
    d=read(root/"regional_light/design.json")
    b=d["uniform_bearing"];g=native_global(folder,b);area=target(g);c=g["configuration"]
    zones=[(b,shape(z["geometry"])) for z in read(root/"regional_light/zones.json")["zones"]]
    gate=np.array([c["gate_east_m"],c["gate_north_m"]])
    pieces,records=plan_blocks(root,area,zones,{b:d["uniform"]},gate,c["survey_spacing_m"],exclusive=True)
    # A stroke lying exactly on a raster boundary belongs to one zone, not both.
    full=read(mission(root,d["uniform"])/"route/global_route.json")
    old=unary_union([LineString([p["curve"]["start"],p["curve"]["end"]]) for p in full["pieces"] if p["kind"]=="survey"])
    cut=[LineString([p.curve.start,p.curve.end]) for p in pieces if p.kind=="survey"]
    if (abs(sum(p.length for p in cut)-old.length)>1e-4 or
            old.difference(unary_union(cut).buffer(1e-7)).length>1e-4):
        raise ValueError("Control must preserve the original imaging lines without duplication")
    if not all(area.buffer(c["maneuver_buffer_m"]+1e-7).covers(LineString([p.curve.start,p.curve.end])) for p in pieces):
        raise ValueError("Control leaves permitted maneuver area")
    path=folder/"design.json";save_json(path,dict(changed_area_pct=0,zones=records,source=str(root/"regional_light/zones.json")))
    prepare("route",folder,SimpleNamespace(planner=PLANNER),g,surface=SURFACE,route_builder=lambda n,r:(pieces,area,path))
