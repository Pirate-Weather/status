"""Write models.json, what each model's page shows: its area on a map, its facts and variables.

Run it when a model, grid or variable list changes:

    uv run --no-project --with shapely --with pyproj python build/build_models.py

build/stores.json is what the published stores say they hold (their "variables"
attribute), plus the MOSMIX stations and the edge of the RAQDPS grid. The grids are
the ones API/request/grid_indexing.py in pirate-weather-code uses. Base map: Natural
Earth (public domain), downloaded to build/cache.
"""

import json
import math
import re
import urllib.request
from pathlib import Path

from pyproj import CRS, Transformer
import shapely
from shapely import affinity
from shapely.geometry import LineString, MultiPolygon, Polygon, box, shape
from shapely.ops import unary_union

HERE = Path(__file__).parent
WORLD = "+proj=longlat +R=6371229"
MAP_WIDTH = 720

# label, group. Every stored variable must be here, so a new one can't be missed.
T, W, P, S, X, A = (
    "Temperature and humidity",
    "Wind",
    "Rain and snow",
    "Cloud, sun and visibility",
    "Pressure and storms",
    "Air quality",
)
GROUPS = (T, W, P, S, X, A)
VARIABLES = {
    ("TMP_2maboveground", "t2m"): ("Temperature", T),
    ("DPT_2maboveground", "d2m"): ("Dew point", T),
    ("RH_2maboveground", "rh"): ("Relative humidity", T),
    ("SPFH_2maboveground",): ("Specific humidity", T),
    ("APTMP_2maboveground",): ("Apparent temperature", T),
    ("UGRD_10maboveground", "VGRD_10maboveground", "u10", "v10", "WIND_10maboveground", "WDIR_10maboveground"): ("Wind speed and direction", W),
    ("GUST_surface", "GUST_10maboveground", "i10fg"): ("Wind gust", W),
    ("PRATE_surface", "tprate"): ("Precipitation rate", P),
    ("APCP_surface", "tp", "PACCUM"): ("Precipitation amount", P),
    ("PPROB", "Precipitation_Prob"): ("Chance of precipitation", P),
    ("APCP_Mean",): ("Average precipitation across the ensemble", P),
    ("APCP_StdDev",): ("Precipitation spread across the ensemble", P),
    ("CSNOW_surface", "CICEP_surface", "CFRZR_surface", "CRAIN_surface", "PTYPE_surface", "ptype", "PWTHER_surfaceMreserved",
     "PTYPE_prob_GE_1_LT_2_prob_fcst_1_1_surface", "PTYPE_prob_GE_3_LT_4_prob_fcst_1_1_surface",
     "PTYPE_prob_GE_5_LT_7_prob_fcst_1_1_surface", "PTYPE_prob_GE_8_LT_9_prob_fcst_1_1_surface",
     "CSNOW_Prob", "CICEP_Prob", "CFRZR_Prob", "CRAIN_Prob",
     "AFRAIN_Prob", "AICEP_Prob", "ARAIN_Prob", "ASNOW_Prob"): ("Precipitation type (rain, snow, sleet, freezing rain)", P),
    ("AFRAIN_Mean", "AICEP_Mean", "ARAIN_Mean", "ASNOW_Mean"): ("Average amount of each precipitation type", P),
    ("TCDC_entireatmosphere", "TCDC_entireatmosphere_consideredasasinglelayer_", "TCDC_surface", "tcc"): ("Cloud cover", S),
    ("VIS_surface", "vis"): ("Visibility", S),
    ("DSWRF_surface",): ("Solar radiation", S),
    ("DUVB_surface", "UVI_surface"): ("UV", S),
    ("TOZNE_entireatmosphere_consideredasasinglelayer_", "TCIOZ_surface"): ("Ozone", S),
    ("PRMSL_meansealevel", "MSLMA_meansealevel", "MSLET_meansealevel", "PRES_meansealevel", "msl"): ("Sea-level pressure", X),
    ("PRES_surface", "PRES_station", "sp"): ("Surface pressure", X),
    ("CAPE_surface",): ("Storm energy (CAPE)", X),
    ("CIN_surface",): ("Storm inhibition (CIN)", X),
    ("N4LFTX_surface", "N4LFTX_500mb", "LFTX_500mb", "LFTX_500M1000mb"): ("Lifted index", X),
    ("KX_surface",): ("K index", X),
    ("VVEL_500mb",): ("Vertical wind at 500 mb", X),
    ("Storm_Distance", "Storm_Direction"): ("Distance and direction to the nearest storm", X),
    ("Lightning_Distance", "Lightning_Direction", "Lightning_Count"): ("Nearby lightning", X),
    ("REFC_entireatmosphere", "REFD_1000maboveground", "REFC_composite"): ("Radar reflectivity", P),
    ("PM2.5", "cnc_PM2_5"): ("Fine particles (PM2.5)", A),
    ("PM10", "cnc_PM10"): ("Coarse particles (PM10)", A),
    ("NO2", "cnc_NO2"): ("Nitrogen dioxide", A),
    ("O3", "cnc_O3"): ("Ground-level ozone", A),
    ("SO2", "cnc_SO2"): ("Sulphur dioxide", A),
    ("cnc_CO",): ("Carbon monoxide", A),
    ("MASSDEN_8maboveground",): ("Smoke near the ground", A),
    ("PM_FRP_column",): ("Wildfire smoke, whole column", A),
    ("BLH",): ("Mixing height", A),
}
LABELS = {code: label for codes, label in VARIABLES.items() for code in codes}
# Bookkeeping for ensemble statistics, not a weather variable
INTERNAL = re.compile(r"Precipitation_Member_Mask_\d+")

CONUS = "The continental US and parts of Canada and Mexico"
RRFS_NOTE = "Experimental. Used only when a request asks for it."
# area, map, grid spacing, how far ahead, time step, updated, what it is for
FACTS = {
    "HRRR": (CONUS, "hrrr", "3 km", "18 hours", "1 hour", "Every hour", "NOAA's high-resolution model, run every hour."),
    "SubH": (CONUS, "hrrr", "3 km", "5 hours", "15 minutes", "Every hour", "The same model as HRRR in 15-minute steps, for minute-by-minute and current conditions."),
    "HRRR_6H": (CONUS, "hrrr", "3 km", "48 hours", "1 hour", "Every 6 hours", "HRRR's longer runs, for hours 18 to 48."),
    "NBM": ("The continental US and nearby waters", "nbm", "2.5 km", "8 days", "1 hour", "Every hour", "NOAA's calibrated blend of many models."),
    "HRDPS": ("Canada and the northern US", "hrdps", "2.5 km", "48 hours", "1 hour", "Every 6 hours", "Environment Canada's high-resolution model."),
    "REPS": ("North America", "reps", "10 km", "72 hours", "1 hour", "Every 6 hours", "Environment Canada's regional ensemble, for the chance and spread of precipitation."),
    "GFS": ("Worldwide", "world", "0.25° (about 28 km)", "10 days", "1 hour", "Every 6 hours", "NOAA's global model."),
    "GEFS": ("Worldwide", "world", "0.25° (about 28 km)", "10 days", "1 hour", "Every 6 hours", "NOAA's global ensemble, for the chance and spread of precipitation."),
    "ECMWF": ("Worldwide", "world", "0.1° (about 11 km)", "10 days", "1 hour", "Every 12 hours", "The European centre's global forecast and ensemble."),
    "ECMWF_AIFS": ("Worldwide", "world", "0.25° (about 28 km)", "10 days", "1 hour", "Every 6 hours", "The European centre's machine-learning forecast."),
    "GDPS": ("Worldwide", "world", "0.15° (about 17 km)", "10 days", "1 hour", "Every 12 hours", "Environment Canada's global model."),
    "GEPS": ("Worldwide", "world", "0.5° (about 55 km)", "10 days", "1 hour", "Every 12 hours", "Environment Canada's global ensemble, for the chance and spread of precipitation."),
    "AIGFS": ("Worldwide", "world", "0.25° (about 28 km)", "10 days", "1 hour", "Every 6 hours", "NOAA's machine-learning version of GFS."),
    "AIGEFS": ("Worldwide", "world", "0.25° (about 28 km)", "10 days", "1 hour", "Every 6 hours", "NOAA's machine-learning ensemble."),
    "CFS": ("Worldwide", "world", "About 0.9° (100 km)", "About 6 months", "1 hour", "Every day", "NOAA's seasonal model, for dates past the 10-day forecast."),
    "RTMA_RU": ("The continental US and nearby waters", "nbm", "2.5 km", "Current conditions only", None, "Every 15 minutes", "NOAA's analysis of what the weather is doing now."),
    "URMA_Hist": ("The continental US and nearby waters", "nbm", "2.5 km", "The past 11 days", "1 hour", "Every hour, about 7 hours behind", "NOAA's best analysis of recent weather, for requests about the past few days."),
    "DWD_MOSMIX": ("{stations} stations worldwide, mostly in Europe", "mosmix", "Within 50 km of a station", "10 days", "1 hour", "Every hour", "The German weather service's forecasts, corrected for each station."),
    "RAQDPS": ("North America", "raqdps", "10 km", "72 hours", "1 hour", "Every 12 hours", "Environment Canada's air quality forecast."),
    "RDAQA": ("North America", "raqdps", "10 km", "Current conditions and the past 48 hours", "1 hour", "Every hour", "Environment Canada's analysis of current air quality."),
    "SILAM": ("Worldwide", "world", "0.2° (about 22 km)", "7 days", "1 hour", "Every day", "The Finnish Meteorological Institute's air quality forecast. Posted about 37 hours after its run time, so its run always looks a day old."),
    "NWS_Alerts": ("The continental US", "nws", None, None, None, "Every 30 minutes", "Watches, warnings and advisories from the US National Weather Service."),
    "WMO_Alerts": ("Countries that share alerts with the WMO or MeteoAlarm", "wmo", None, None, None, "Every hour", "Official alerts from weather services around the world."),
    "LibreWXR": ("Worldwide, where radar or satellite data exist", "world", "0.04° (about 4 km)", "90 minutes", "10 minutes", "Every 10 minutes", "A worldwide radar picture and its short forecast, for minute-by-minute precipitation."),
    "RRFS": (CONUS, "hrrr", "3 km", "18 hours", "1 hour", "Every 3 hours", f"NOAA's next-generation high-resolution model. {RRFS_NOTE}"),
    "RRFS_6H": (CONUS, "hrrr", "3 km", "83 hours", "1 hour", "Every 6 hours", f"RRFS's longer runs, for hours 18 to 83. {RRFS_NOTE}"),
    "RRFS_SubH": (CONUS, "hrrr", "3 km", "5 hours", "15 minutes", "Every hour", f"RRFS in 15-minute steps. {RRFS_NOTE}"),
    "RRFS_NA": ("North America", "rrfs_na", "13 km", "18 hours", "1 hour", "Every 6 hours", f"RRFS for the whole continent. {RRFS_NOTE}"),
    "RRFS_NA_6H": ("North America", "rrfs_na", "13 km", "83 hours", "1 hour", "Every 6 hours", f"RRFS's longer runs for the whole continent. {RRFS_NOTE}"),
}


def grid_edge(crs: str, x0: float, y0: float, dx: float, dy: float, nx: int, ny: int):
    """The outline of a projected grid as lon/lat points."""
    to_world = Transformer.from_crs(CRS(crs), CRS(WORLD), always_xy=True)
    steps, x1, y1 = 40, x0 + dx * (nx - 1), y0 + dy * (ny - 1)
    along = [i / steps for i in range(steps)]
    corners = [(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]
    points = [
        (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)
        for a, b in zip(corners, corners[1:])
        for t in along
    ]
    return [to_world.transform(x, y) for x, y in points]


def lambert_edge(lon0, lat0, first_lon, first_lat, spacing, nx, ny):
    crs = f"+proj=lcc +lat_1={lat0} +lat_2={lat0} +lat_0={lat0} +lon_0={lon0} +R=6371229"
    x0, y0 = Transformer.from_crs(CRS(WORLD), CRS(crs), always_xy=True).transform(first_lon, first_lat)
    return grid_edge(crs, x0, y0, spacing, spacing, nx, ny)


def rotated_edge(pole_lat, pole_lon, first_lat, first_lon, step, nlat, nlon):
    """Same formula as API/request/grid_indexing.py _rotated_to_geographic."""
    def geographic(lon, lat):
        lat, lon, plat, plon = map(math.radians, (lat, lon, pole_lat, pole_lon))
        y = math.asin(math.sin(lat) * math.sin(plat) + math.cos(lat) * math.cos(plat) * math.cos(lon))
        x = plon + math.atan2(-math.cos(lat) * math.sin(lon), math.sin(lat) * math.cos(plat) - math.cos(lat) * math.sin(plat) * math.cos(lon))
        return (math.degrees(x) + 180) % 360 - 180, math.degrees(y)
    lon1, lat1 = first_lon + step * (nlon - 1), first_lat + step * (nlat - 1)
    corners = [(first_lon, first_lat), (lon1, first_lat), (lon1, lat1), (first_lon, lat1), (first_lon, first_lat)]
    return [geographic(a[0] + (b[0] - a[0]) * i / 40, a[1] + (b[1] - a[1]) * i / 40) for a, b in zip(corners, corners[1:]) for i in range(40)]


def natural_earth(name: str) -> list:
    cached = HERE / "cache" / f"{name}.json"
    if not cached.exists():
        cached.parent.mkdir(exist_ok=True)
        url = f"https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/{name}.geojson"
        urllib.request.urlretrieve(url, cached)
    return [shape(f["geometry"]) for f in json.loads(cached.read_text())["features"]]


def svg_path(geometry, closed: bool) -> str:
    """An SVG path in whole tenths of a unit, relative moves, to keep the file small."""
    parts = []
    def ring(coords):
        points = [(round(x, 1), round(y, 1)) for x, y in coords]
        points = [p for i, p in enumerate(points) if i == 0 or p != points[i - 1]]
        if len(points) < (4 if closed else 2):
            return
        parts.append("M" + "L".join(f"{x:g} {y:g}" for x, y in (points[:-1] if closed else points)) + ("Z" if closed else ""))
    for geom in getattr(geometry, "geoms", [geometry]):
        if isinstance(geom, Polygon):
            ring(geom.exterior.coords)
            for hole in geom.interiors:
                ring(hole.coords)
        elif isinstance(geom, LineString):
            ring(geom.coords)
    return "".join(parts)


def regional_map(edge) -> dict:
    """An area seen from straight above its centre, with coasts and borders around it."""
    ring = [(math.cos(math.radians(b)) * math.cos(math.radians(a)), math.cos(math.radians(b)) * math.sin(math.radians(a)), math.sin(math.radians(b))) for a, b in edge]
    x, y, z = (sum(axis) for axis in zip(*ring))
    lon0, lat0 = math.degrees(math.atan2(y, x)), math.degrees(math.atan2(z, math.hypot(x, y)))
    project = Transformer.from_crs(CRS(WORLD), CRS(f"+proj=laea +lat_0={lat0} +lon_0={lon0} +R=6371229"), always_xy=True).transform
    area = Polygon([project(*point) for point in edge]).buffer(0)
    left, bottom, right, top = area.bounds
    pad = 0.06 * max(right - left, top - bottom)
    frame = box(left - pad, bottom - pad, right + pad, top + pad)
    scale = MAP_WIDTH / (frame.bounds[2] - frame.bounds[0])
    height = (frame.bounds[3] - frame.bounds[1]) * scale
    def distance(lon, lat):
        """Degrees from the map's centre. The far side of the globe folds over, so it is left out."""
        a, b, c, d = map(math.radians, (lon, lat, lon0, lat0))
        return math.degrees(math.acos(max(-1, min(1, math.sin(b) * math.sin(d) + math.cos(b) * math.cos(d) * math.cos(a - c)))))

    def to_map(geom):
        return affinity.scale(affinity.translate(geom, -frame.bounds[0], -frame.bounds[3]), scale, -scale, origin=(0, 0))
    def layer(name, polygons):
        kept = []
        for geom in natural_earth(name):
            for part in getattr(geom, "geoms", [geom]):
                coords = part.exterior.coords if polygons else part.coords
                if min(distance(a, b) for a, b in coords) > 75:
                    continue
                moved = shapely.transform(part, lambda points: list(zip(*project(points[:, 0], points[:, 1]))))
                moved = moved.buffer(0) if polygons else moved
                clipped = moved.intersection(frame)
                if not clipped.is_empty:
                    kept.append(clipped)
        merged = unary_union(kept)
        merged = to_map(merged).simplify(0.6)
        if polygons:
            merged = MultiPolygon([p for p in getattr(merged, "geoms", [merged]) if isinstance(p, Polygon) and p.area > 6])
        return svg_path(merged, polygons)
    return {
        "width": MAP_WIDTH,
        "height": round(height),
        "land": layer("ne_50m_land", True),
        "borders": layer("ne_50m_admin_0_boundary_lines_land", False),
        "regions": layer("ne_50m_admin_1_states_provinces_lines", False),
        "area": svg_path(to_map(area).simplify(0.4), True),
    }


def world_map() -> dict:
    scale = MAP_WIDTH / 360
    land = unary_union([g.buffer(0) for g in natural_earth("ne_110m_land")])
    land = affinity.scale(affinity.translate(land, 180, -90), scale, -scale, origin=(0, 0)).simplify(0.3)
    return {"width": MAP_WIDTH, "height": MAP_WIDTH // 2, "land": svg_path(land, True)}


def main() -> None:
    stores = json.loads((HERE / "stores.json").read_text())
    world, scale = world_map(), MAP_WIDTH / 360
    wmo = [(-180, 85), (180, 85), (180, -60), (-180, -60)]
    maps = {
        "world": {**world, "area": f"M0 0H{MAP_WIDTH}V{MAP_WIDTH // 2}H0Z"},
        "wmo": {**world, "area": "M" + "L".join(f"{(x + 180) * scale:g} {(90 - y) * scale:g}" for x, y in wmo) + "Z"},
        "mosmix": {**world, "dots": [[round((x + 180) * scale), round((90 - y) * scale)] for x, y in stores["stations"]]},
        "hrrr": regional_map(lambert_edge(262.5, 38.5, 237.280472, 21.138123, 3000, 1799, 1059)),
        "nbm": regional_map(lambert_edge(265, 25, 233.723448, 19.229, 2539.703, 2345, 1597)),
        "hrdps": regional_map(rotated_edge(36.08852, 65.305142, -12.302501, 345.17878, 0.0225, 1290, 2540)),
        "reps": regional_map(rotated_edge(25.64728, 89.555534, -50.760002, 312.289478, 0.09, 960, 908)),
        "rrfs_na": regional_map(rotated_edge(35.0, 67.0, -36.9303, -61.0, 0.1083, 683, 1127)),
        "raqdps": regional_map([tuple(p) for p in stores["raqdps_edge"]]),
        "nws": regional_map([(x, 24) for x in range(-127, -65)] + [(-65, y) for y in range(24, 50)] + [(x, 50) for x in range(-65, -127, -1)] + [(-127, y) for y in range(50, 24, -1)]),
    }
    models = {}
    for key, (area, map_name, spacing, reach, step, updated, about) in FACTS.items():
        codes = [c for c in stores["stores"][key] or [] if not INTERNAL.fullmatch(c)]
        unknown = [c for c in codes if c not in LABELS]
        if unknown:
            raise SystemExit(f"{key}: add {unknown} to VARIABLES")
        variables = {}
        for group in GROUPS:
            labels = dict.fromkeys(LABELS[c][0] for c in codes if LABELS[c][1] == group)
            if labels:
                variables[group] = list(labels)
        facts = {"Area": area.format(stations=f"{stores['station_count']:,}"), "Grid spacing": spacing, "Covers": reach, "Stored every": step, "Updated": updated}
        models[key] = {"about": about, "map": map_name, "facts": {k: v for k, v in facts.items() if v}, "variables": variables}
    missing = set(stores["stores"]) - set(models)
    if missing:
        raise SystemExit(f"No page facts for {missing}")
    out = HERE.parent / "models.json"
    out.write_text(json.dumps({"models": models, "maps": maps}, ensure_ascii=False, separators=(",", ":")))
    print(f"{out.name}: {len(models)} models, {out.stat().st_size // 1024} KB;", {k: (v['height'], len(json.dumps(v)) // 1024) for k, v in maps.items()})


if __name__ == "__main__":
    main()
