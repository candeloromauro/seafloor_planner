"""Check where mapped terrain is available for a model ROV. Not a collision check."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import rasterio
from affine import Affine
from rasterio.features import shapes
from rasterio.warp import transform_geom
from shapely.geometry import LineString, Point, mapping, shape
from shapely.ops import unary_union


def read(path):
    return json.loads(path.read_text())


def support_polygon(mask, transform, aoi):
    # Band 3 indexes each bilinear rectangle by its NW sample, not by
    # its NW pixel corner. Preserve internal nodata holes as well as the AOI.
    grid = transform * Affine.translation(.5, .5)
    polygons = (shape(g) for g, _ in shapes(mask.astype("uint8"), mask=mask, transform=grid))
    return unary_union(list(polygons)).intersection(aoi)


def horizontal_radius(vehicle, box):
    """Heading-independent study bound, including all intermediate yaw angles."""
    axes = {a["axis"]: a["tracking_tolerance"]["value"] for a in vehicle["axes"]}
    if not box["includes_payload_sweep"] or box["reference_frame"] != vehicle["body_frame"]["id"]:
        raise ValueError("Expected a whole-assembly box in the selected vehicle frame")
    size, center = (np.asarray(box[key]["value"]) for key in ("size_xyz_m", "center_m"))
    margin = vehicle["minimum_hull_clearance_m"]["value"]
    errors = np.array([axes[key] for key in ("surge", "sway", "heave", "roll", "pitch")])
    if not (np.isfinite([*errors, *size, *center, margin]).all() and (size>0).all()
            and (errors>=0).all() and margin>=0):
        raise ValueError("Missing or inconsistent envelope data")
    extent = abs(center) + size/2 + margin + errors[:3]
    # The nominal body is level. A bounded roll/pitch rotation displaces
    # any corner by at most 2 |r| sin((roll_bound + pitch_bound)/2).
    angle = np.deg2rad(min(errors[3:].sum(), 180))
    return float(np.linalg.norm(extent[:2]) + 2*np.linalg.norm(extent)*np.sin(angle/2))


def moving_line(curve, step):
    a, b = np.array(curve["start"]), np.array(curve["end"])
    if curve["type"] == "straight":
        return LineString([a,b])
    if curve["type"] != "mirrored_fermat":
        raise ValueError(f"Unrecognized moving curve: {curve['type']}")
    u_max, scale = curve["u_max"], curve["scale_m"]
    # The arclength derivative is scale * sqrt(1+4u^4); bound chord
    # spacing even at the fast end of each half of the mirrored curve.
    n = max(2, int(np.ceil(u_max*scale*np.sqrt(1+4*u_max**4)/step)))
    u = np.linspace(0,u_max,n+1)
    turn, h = curve["turn_rad"], curve["heading_rad"]
    d = np.sign(turn)*u*u
    def offset(theta):
        return (scale*u[:,None])*np.column_stack((np.cos(theta),np.sin(theta)))
    return LineString(np.vstack((a+offset(h+d), (b-offset(h+turn-d))[-2::-1])))


def evaluate(route, support, radius, step):
    # A circumscribed vehicle disk is deliberately stricter than an oriented
    # box. The GEOS round buffer is polygonal; compensate for its chord sag.
    # Also reserve a curvature-based allowance for linearizing the route.
    k = max((p["curve"]["max_abs_curvature_inv_m"] or 0 for p in route["pieces"]), default=0)
    q = 32
    inset = (radius+k*step**2/8)/np.cos(np.pi/(4*q))
    interior = support.buffer(-inset, quad_segs=q)
    by_kind, turns, unknown_turns = {}, 0, 0
    for p in route["pieces"]:
        c = p["curve"]
        if c["type"] == "stationary_yaw":
            turns += 1
            unknown_turns += not interior.covers(Point(c["start"]))
            continue
        line = moving_line(c, step)
        if not line.length:
            continue
        # Intersect each piece separately: retraced connections cost distance
        # on each traversal. Scale the tiny chord approximation to analytic length.
        length = c["length_m"]
        row = by_kind.setdefault(p["kind"], np.zeros(3))
        row += [length, length*line.intersection(support).length/line.length,
                length*line.intersection(interior).length/line.length]
    total, center, envelope = sum(by_kind.values())
    if not np.isclose(total,route["complete_planar_length_m"]):
        raise ValueError("Analytic length differs from the route manifest")
    return dict(moving_m=total, center_supported_m=center, envelope_supported_m=envelope,
                envelope_supported_pct=100*envelope/total, unresolved_envelope_m=total-envelope,
                stationary_yaws=turns, stationary_yaws_without_full_support=unknown_turns,
                by_kind={k:dict(zip(("moving_m","center_supported_m","envelope_supported_m"),v))
                         for k,v in by_kind.items()})


def corridor_request(route, support, radius, step):
    """Union of needed map patches, not a list of suspected obstructions."""
    traces = []
    for p in route["pieces"]:
        c = p["curve"]
        trace = Point(c["start"]) if c["type"]=="stationary_yaw" else moving_line(c,step)
        traces.append(trace)
    k = max(p["curve"]["max_abs_curvature_inv_m"] or 0 for p in route["pieces"])
    outer_radius = (radius+k*step**2/8)/np.cos(np.pi/128)
    return unary_union([t.buffer(outer_radius,quad_segs=32) for t in traces]).difference(support)


def run(docs, planner, output, steps, map_output=None):
    study = docs/"results/case1_simplified_t1_global"
    routes = docs/"results/case1_uniform_turn_modes"
    grid = study/"screen_grid.tif"
    poly = planner/"examples/Case1/mission_aoi.geojson"
    vehicle_file = planner/"config/shared/equipment/vehicles/rov_lass.json"
    vehicle = read(vehicle_file)
    box_file = (vehicle_file.parent/vehicle["hull_geometry_file"]["value"]).resolve()
    files = [grid,poly,vehicle_file,box_file, Path(__file__)]
    radius = horizontal_radius(vehicle, read(box_file))
    modes = ("planner_selected","adjacent_pivot","adjacent_wide")
    if output.exists() or (map_output is not None and map_output.exists()):
        raise FileExistsError("Use fresh output paths")
    result, features = {}, []
    with rasterio.open(grid) as ds:
        if ds.descriptions[2] != "supported_interpolation_rectangle":
            raise ValueError("Expected the acoustic screen's bilinear support raster")
        for mode in modes:
            source = routes/mode/"global_route.json"
            route = read(source)
            files.append(source)
            if (route["turn_mode"] != mode or ds.crs != rasterio.crs.CRS.from_string(route["metric_crs"])
                    or route["target_polygon_sha256"] != sha256(poly.read_bytes()).hexdigest()):
                raise ValueError("Route mode, polygon or CRS does not match the experiment")
            if mode=="adjacent_pivot" and route["pivot_model"]["vehicle_sha256"]!=sha256(vehicle_file.read_bytes()).hexdigest():
                raise ValueError("Vehicle differs from the one used to generate pivot turns")
            area = shape(transform_geom(route["configuration"]["polygon_crs"],ds.crs,
                                        read(poly)["features"][0]["geometry"]))
            support = support_polygon(ds.read(3)==1, ds.transform, area)
            result[mode] = {str(step):evaluate(route,support,radius,step) for step in steps}
            if map_output:
                patch = corridor_request(route,support,radius,min(steps))
                features.append(dict(type="Feature",properties=dict(turn_mode=mode,
                     missing_model_support_m2=patch.area, meaning="bathymetry to verify, not obstacles"),
                     geometry=transform_geom(ds.crs,"OGC:CRS84",mapping(patch))))
    report = dict(study="Simplified Case 1: terrain support only, not vertical clearance or safety",
                  provisional_enclosing_radius_m=radius, linearization_steps_m=steps,
                  sha256={str(f):sha256(f.read_bytes()).hexdigest() for f in files}, modes=result)
    output.parent.mkdir(exist_ok=True,parents=True)
    with output.open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
        f.write("\n")
    if map_output:
        map_output.parent.mkdir(exist_ok=True,parents=True)
        with map_output.open("x") as f:
            json.dump(dict(type="FeatureCollection",features=features),f,allow_nan=False)
            f.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--planner",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True,help="New JSON report; never overwrites a run")
    p.add_argument("--map-output",type=Path,help="Optional GeoJSON of additional bathymetry to verify, by mode")
    p.add_argument("--steps",type=float,nargs="+",default=[0.25,0.125])
    args=p.parse_args()
    if not all(np.isfinite(x) and x>0 for x in args.steps) or len(set(args.steps))!=len(args.steps):
        p.error("Steps must be finite, positive, and distinct")
    run(Path(__file__).resolve().parents[1],args.planner.resolve(),args.output,args.steps,args.map_output)
