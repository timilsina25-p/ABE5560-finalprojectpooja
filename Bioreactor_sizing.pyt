import csv
import math
import os
import re
import traceback
import arcpy

sq_m_per_acre = 4046.8564224
inches_to_meters = 0.0254
cms_to_m_per_hr = 36.0  # 1 cm/s = 0.01 m/s * 3600 s/hr = 36 m/hr

woodchip_presets = {
    "Shredded Woodchip": {"ne": 0.54, "ksat_cms": 10.51},
    "Arborist Ash": {"ne": 0.44, "ksat_cms": 6.85},
    "Unscreened": {"ne": 0.43, "ksat_cms": 9.26},
    "Screened": {"ne": 0.45, "ksat_cms": 13.85},
    "Standard Woodchip": {"ne": 0.53, "ksat_cms": 11.61},
}

hrt_options = [4.0, 8.0, 12.0]


def sanitize_gdb_name(name):
  """Sanitize a string so it is a valid geodatabase feature class name."""
  cleaned = re.sub(r"[^A-Za-z0-9_]+", "_", str(name)).strip("_")
  if cleaned and cleaned[0].isdigit():
    cleaned = f"fc_{cleaned}"
  return cleaned


def build_default_output_fc(in_fc_path, hrt_val, media_type):
  """Build <Workspace>/<InputName>_<HRT>hr_<Woodchip> from input FC, HRT, and media."""
  desc = arcpy.Describe(in_fc_path)
  catalog_path = desc.catalogPath
  workspace = os.path.dirname(catalog_path)
  base_name = os.path.splitext(os.path.basename(catalog_path))[0]

  hrt_num = float(hrt_val)
  hrt_tag = (
      f"{int(hrt_num)}hr"
      if hrt_num.is_integer()
      else f"{str(hrt_num).replace('.', 'p')}hr"
  )
  media_tag = sanitize_gdb_name(media_type)
  out_name = sanitize_gdb_name(f"{base_name}_{hrt_tag}_{media_tag}")

  # Add .shp extension only if output workspace is a folder rather than a geodatabase
  if workspace and not workspace.lower().endswith((".gdb", ".mdb", ".sde")):
    out_name = f"{out_name}.shp"

  return os.path.join(workspace, out_name) if workspace else out_name


def extract_huc12(fbnd_id, source_path):
  """Extract 12-digit HUC12 code from FBndID (e.g., F070801050404_4) or path."""
  for text in (fbnd_id, source_path):
    if text:
      match = re.search(r"(\d{12})", str(text))
      if match:
        return match.group(1)
  return "UNKNOWN"


def calculate_peak_and_design_flow(acres, dc_in_day, peak_coeff_pct=20.0):
  """Step 1 & 2: Compute Q_peak from drainage area and drainage coefficient,

  then Q_design = (peak_coeff_pct / 100) * Q_peak.
  """
  if acres is None or acres <= 0:
    raise ValueError(f"Drainage area must be positive; received {acres}.")
  if dc_in_day <= 0:
    raise ValueError(
        f"Drainage coefficient must be positive; received {dc_in_day}."
    )
  if not (0.0 < peak_coeff_pct <= 100.0):
    raise ValueError(
        "Peak flow coefficient must be between 0 and 100%; received"
        f" {peak_coeff_pct}."
    )

  area_m2 = acres * sq_m_per_acre
  dc_m_day = dc_in_day * inches_to_meters
  q_peak_m3hr = (area_m2 * dc_m_day) / 24.0
  q_design_m3hr = q_peak_m3hr * (peak_coeff_pct / 100.0)
  q_bypass_peak_m3hr = q_peak_m3hr - q_design_m3hr

  return q_peak_m3hr, q_design_m3hr, q_bypass_peak_m3hr


def size_single_bioreactor(
    acres,
    min_acres_acpf,
    media_props,
    hrt_hr,
    dc_in_day=0.375,
    peak_coeff_pct=20.0,
    sat_depth_m=0.90,
    head_loss_m=0.30,
    aspect_ratio=4.0,
):
  """Full 4-step bioreactor sizing workflow:

  1. Q_peak from drainage area & drainage coefficient
  2. Q_design from Q_peak * peak_coeff_pct (default 20%)
  3. V_sat from Q_design, HRT, and drainable porosity (ne)
  4. Trench geometry (W, L at 4:1 ratio) checked against Ksat via Darcy's Law
  """
  ne = float(media_props["ne"])
  ksat_cms = float(media_props["ksat_cms"])
  ksat_m_hr = ksat_cms * cms_to_m_per_hr

  # Step 1 & 2: Q_peak and Q_design (20% of Q_peak by default)
  q_peak_m3hr, q_design_m3hr, q_bypass_peak_m3hr = calculate_peak_and_design_flow(
      acres, dc_in_day, peak_coeff_pct
  )

  # Step 3: Saturated woodchip volume (V_sat) from Q_design, HRT, and drainable porosity
  v_sat_m3 = (q_design_m3hr * hrt_hr) / ne

  # Step 4: Trench geometry (L:W = 4:1) & Darcy's Law verification using Ksat
  d_min_darcy = (aspect_ratio * q_design_m3hr) / (ksat_m_hr * head_loss_m)
  darcy_adjusted = d_min_darcy > sat_depth_m
  d_gov_m = max(sat_depth_m, d_min_darcy)

  width_m = math.sqrt(v_sat_m3 / (aspect_ratio * d_gov_m))
  length_m = aspect_ratio * width_m

  a_cross_m2 = width_m * d_gov_m
  q_cap_m3hr = ksat_m_hr * a_cross_m2 * (head_loss_m / length_m)

  # Surface footprint area (L * W) and comparison to ACPF 0.5% rule
  area_m2 = length_m * width_m
  area_acres = area_m2 / sq_m_per_acre
  acpf_ratio = (area_acres / min_acres_acpf) if min_acres_acpf > 0 else 0.0
  fits_acpf = "Yes" if area_acres <= min_acres_acpf else "Exceeds"

  return {
      "Q_Peak_m3hr": round(q_peak_m3hr, 3),
      "Peak_Pct": round(peak_coeff_pct, 1),
      "Q_Design_m3hr": round(q_design_m3hr, 3),
      "Q_PeakBypass_m3hr": round(q_bypass_peak_m3hr, 3),
      "V_Sat_m3": round(v_sat_m3, 2),
      "SatDepth_m": round(d_gov_m, 2),
      "Width_m": round(width_m, 2),
      "Length_m": round(length_m, 2),
      "LW_Ratio": round(length_m / width_m, 2),
      "Q_Cap_m3hr": round(q_cap_m3hr, 3),
      "Darcy_Adj": "Yes" if darcy_adjusted else "No",
      "Area_m2": round(area_m2, 2),
      "Area_Acres": round(area_acres, 4),
      "ACPF_MinAc": round(min_acres_acpf, 4),
      "ACPF_Ratio": round(acpf_ratio, 2),
      "Fits_ACPF": fits_acpf,
  }


def get_polygon_orientation_rad(geom):
  """Estimate dominant orientation angle (radians) from the longest boundary segment."""
  best_len = -1.0
  angle_rad = 0.0
  for part in geom:
    pts = [p for p in part if p is not None]
    for i in range(len(pts) - 1):
      dx = pts[i + 1].X - pts[i].X
      dy = pts[i + 1].Y - pts[i].Y
      seg_len = math.hypot(dx, dy)
      if seg_len > best_len:
        best_len = seg_len
        angle_rad = math.atan2(dy, dx)
  return angle_rad


def build_oriented_trench_polygon(geom, length_m, width_m, spatial_ref):
  """Build an exact Length_m x Width_m rectangular polygon centered on the

  ACPF candidate polygon and aligned with its longest edge.
  """
  center = geom.trueCentroid
  cx, cy = center.X, center.Y
  theta = get_polygon_orientation_rad(geom)

  half_l = length_m / 2.0
  half_w = width_m / 2.0

  local_corners = [
      (-half_l, -half_w),
      (half_l, -half_w),
      (half_l, half_w),
      (-half_l, half_w),
      (-half_l, -half_w),
  ]

  cos_t = math.cos(theta)
  sin_t = math.sin(theta)
  ring = arcpy.Array()

  for lx, ly in local_corners:
    rx = cx + (lx * cos_t - ly * sin_t)
    ry = cy + (lx * sin_t + ly * cos_t)
    ring.add(arcpy.Point(rx, ry))

  return arcpy.Polygon(ring, spatial_ref)


def read_acpf_sites(in_fc):
  """Read candidate bioreactor site attributes from an ACPF output feature class."""
  catalog_path = arcpy.Describe(in_fc).catalogPath
  fields_map = {f.name.lower(): f.name for f in arcpy.ListFields(in_fc)}

  for req in ["bioreacid", "acres", "min_acres"]:
    if req not in fields_map:
      raise RuntimeError(f"Required ACPF field '{req}' not found in {in_fc}.")

  f_id = fields_map["bioreacid"]
  f_acres = fields_map["acres"]
  f_min_ac = fields_map["min_acres"]
  f_fbnd = fields_map.get("fbndid")
  f_hydric = fields_map.get("pcthydric")
  f_elev = fields_map.get("elev")

  read_cols = [
      c for c in [f_id, f_acres, f_min_ac, f_fbnd, f_hydric, f_elev] if c
  ]
  sites = []

  with arcpy.da.SearchCursor(in_fc, read_cols) as cursor:
    for row in cursor:
      rec = dict(zip(read_cols, row))
      acres_val = rec[f_acres]
      if acres_val is None or float(acres_val) <= 0:
        arcpy.AddWarning(
            f"Skipping bioreacID={rec[f_id]} due to invalid acres ({acres_val})."
        )
        continue

      fbnd_val = str(rec[f_fbnd]) if f_fbnd and rec[f_fbnd] else ""
      sites.append({
          "HUC12": extract_huc12(fbnd_val, catalog_path),
          "bioreacID": int(rec[f_id]),
          "FBndID": fbnd_val,
          "acres": float(acres_val),
          "min_acres": float(rec[f_min_ac]) if rec[f_min_ac] else 0.0,
          "pcthydric": (
              float(rec[f_hydric])
              if f_hydric and rec[f_hydric] is not None
              else 0.0
          ),
          "elev_m": (
              round(float(rec[f_elev]) / 100.0, 2)
              if f_elev and rec[f_elev] is not None
              else 0.0
          ),
      })

  return sites, f_id


class Toolbox(object):

  def __init__(self):
    self.label = "Denitrifying Bioreactor Sizing Toolbox"
    self.alias = "bioreactorsizing"
    self.tools = [SingleScenarioSizingTool]


class SingleScenarioSizingTool(object):

  def __init__(self):
    self.label = "Size Bioreactors for Selected Woodchip & HRT"
    self.description = (
        "Computes Q_peak, Q_design (20% of Q_peak), saturated volume V_sat "
        "from HRT and drainable porosity, and 4:1 trench geometry from Ksat, "
        "drawing the sized bioreactor footprints on the map."
    )
    self.canRunInBackground = False

  def getParameterInfo(self):
    p0 = arcpy.Parameter(
        displayName="Input ACPF Bioreactor Possibility Feature Class",
        name="in_bioreactors",
        datatype="GPFeatureLayer",
        parameterType="Required",
        direction="Input",
    )

    p1 = arcpy.Parameter(
        displayName="Drainage Coefficient (inches/day)",
        name="dc_in_day",
        datatype="GPDouble",
        parameterType="Required",
        direction="Input",
    )
    p1.value = 0.375

    p2 = arcpy.Parameter(
        displayName="Peak Flow Design Coefficient (% of Q_peak)",
        name="peak_coeff_pct",
        datatype="GPDouble",
        parameterType="Required",
        direction="Input",
    )
    p2.value = 20.0

    p3 = arcpy.Parameter(
        displayName="Select Target Hydraulic Retention Time (HRT, hours)",
        name="hrt_hr",
        datatype="GPDouble",
        parameterType="Required",
        direction="Input",
    )
    p3.filter.type = "ValueList"
    p3.filter.list = hrt_options
    p3.value = 8.0

    p4 = arcpy.Parameter(
        displayName="Select Woodchip Media Type",
        name="media_type",
        datatype="GPString",
        parameterType="Required",
        direction="Input",
    )
    p4.filter.type = "ValueList"
    p4.filter.list = list(woodchip_presets.keys())
    p4.value = "Standard Woodchip"

    p5 = arcpy.Parameter(
        displayName="Baseline Saturated Woodchip Depth (m)",
        name="sat_depth_m",
        datatype="GPDouble",
        parameterType="Required",
        direction="Input",
    )
    p5.value = 0.90

    p6 = arcpy.Parameter(
        displayName="Design Hydraulic Head Loss (m)",
        name="head_loss_m",
        datatype="GPDouble",
        parameterType="Required",
        direction="Input",
    )
    p6.value = 0.30

    p7 = arcpy.Parameter(
        displayName="Target Length-to-Width Ratio",
        name="aspect_ratio",
        datatype="GPDouble",
        parameterType="Required",
        direction="Input",
    )
    p7.value = 4.0

    p8 = arcpy.Parameter(
        displayName="Output Sized Bioreactor Feature Class (Map Polygons)",
        name="out_fc",
        datatype="DEFeatureClass",
        parameterType="Required",
        direction="Output",
    )

    p9 = arcpy.Parameter(
        displayName="Output Site Sizing CSV File (Optional)",
        name="out_csv",
        datatype="DEFile",
        parameterType="Optional",
        direction="Output",
    )

    return [p0, p1, p2, p3, p4, p5, p6, p7, p8, p9]

  def isLicensed(self):
    return True

  def updateParameters(self, parameters):
    in_fc_param = parameters[0]
    hrt_param = parameters[3]
    media_param = parameters[4]
    out_fc_param = parameters[8]

    if in_fc_param.value and hrt_param.value is not None and media_param.value:
      if (
          in_fc_param.altered
          or hrt_param.altered
          or media_param.altered
          or not out_fc_param.altered
      ):
        if not out_fc_param.hasBeenValidated or not out_fc_param.altered:
          try:
            out_fc_param.value = build_default_output_fc(
                in_fc_param.valueAsText,
                hrt_param.value,
                media_param.valueAsText,
            )
          except Exception:
            pass
    return

  def updateMessages(self, parameters):
    return

  def execute(self, parameters, messages):
    arcpy.env.overwriteOutput = True

    in_fc = parameters[0].valueAsText
    dc_in_day = float(parameters[1].value)
    peak_coeff_pct = float(parameters[2].value)
    hrt_hr = float(parameters[3].value)
    media_type = parameters[4].valueAsText
    sat_depth_m = float(parameters[5].value)
    head_loss_m = float(parameters[6].value)
    aspect_ratio = float(parameters[7].value)
    out_fc = parameters[8].valueAsText
    out_csv = parameters[9].valueAsText

    try:
      desc = arcpy.Describe(in_fc)
      sr = desc.spatialReference
      if sr.type != "Projected":
        arcpy.AddWarning(
            "Input layer is not in a projected coordinate system; meter-based "
            "L x W map geometry requires a projected CRS (e.g., UTM Zone 15N)."
        )

      media_props = woodchip_presets[media_type]
      sites, f_id = read_acpf_sites(in_fc)

      if not sites:
        arcpy.AddWarning("No valid candidate bioreactor sites found in input.")

      arcpy.AddMessage(
          f"Sizing {len(sites)} sites: Q_design = {peak_coeff_pct}% of Q_peak, "
          f"HRT = {hrt_hr} hr, Media = '{media_type}' "
          f"(ne={media_props['ne']}, Ksat={media_props['ksat_cms']} cm/s)..."
      )

      results_by_id = {}
      csv_rows = []

      for s in sites:
        sized = size_single_bioreactor(
            acres=s["acres"],
            min_acres_acpf=s["min_acres"],
            media_props=media_props,
            hrt_hr=hrt_hr,
            dc_in_day=dc_in_day,
            peak_coeff_pct=peak_coeff_pct,
            sat_depth_m=sat_depth_m,
            head_loss_m=head_loss_m,
            aspect_ratio=aspect_ratio,
        )
        row_dict = {
            "HUC12": s["HUC12"],
            "bioreacID": s["bioreacID"],
            "FBndID": s["FBndID"],
            "Drain_Acres": round(s["acres"], 2),
            "PctHydric": round(s["pcthydric"], 2),
            "Elev_m": s["elev_m"],
            "Media_Type": media_type,
            "Porosity_ne": media_props["ne"],
            "Ksat_cms": media_props["ksat_cms"],
            "HRT_hr": hrt_hr,
            **sized,
        }
        results_by_id[s["bioreacID"]] = row_dict
        csv_rows.append(row_dict)

      # Copy template features and replace each polygon's SHAPE@ with true L x W rectangle
      arcpy.management.CopyFeatures(in_fc, out_fc)

      add_schema = [
          ("HUC12", "TEXT", 16),
          ("Media_Type", "TEXT", 32),
          ("Porosity_ne", "DOUBLE"),
          ("Ksat_cms", "DOUBLE"),
          ("HRT_hr", "DOUBLE"),
          ("Q_Peak_m3hr", "DOUBLE"),
          ("Peak_Pct", "DOUBLE"),
          ("Q_Design_m3hr", "DOUBLE"),
          ("Q_PeakBypass_m3hr", "DOUBLE"),
          ("V_Sat_m3", "DOUBLE"),
          ("SatDepth_m", "DOUBLE"),
          ("Width_m", "DOUBLE"),
          ("Length_m", "DOUBLE"),
          ("LW_Ratio", "DOUBLE"),
          ("Q_Cap_m3hr", "DOUBLE"),
          ("Darcy_Adj", "TEXT", 8),
          ("Area_m2", "DOUBLE"),
          ("Area_Acres", "DOUBLE"),
          ("ACPF_Ratio", "DOUBLE"),
          ("Fits_ACPF", "TEXT", 12),
      ]
      for col in add_schema:
        if col[1] == "TEXT":
          arcpy.management.AddField(out_fc, col[0], col[1], field_length=col[2])
        else:
          arcpy.management.AddField(out_fc, col[0], col[1])

      update_cols = ["SHAPE@", f_id] + [col[0] for col in add_schema]
      with arcpy.da.UpdateCursor(out_fc, update_cols) as ucur:
        for row in ucur:
          geom = row[0]
          bid = int(row[1])
          if bid in results_by_id and geom is not None:
            match = results_by_id[bid]
            row[0] = build_oriented_trench_polygon(
                geom=geom,
                length_m=match["Length_m"],
                width_m=match["Width_m"],
                spatial_ref=sr,
            )
            for idx, col_name in enumerate(update_cols[2:], start=2):
              row[idx] = match[col_name]
            ucur.updateRow(row)

      arcpy.AddMessage(
          f"Created scaled bioreactor map feature class: {out_fc}"
      )

      if out_csv:
        if not out_csv.lower().endswith(".csv"):
          out_csv += ".csv"
        fieldnames = list(csv_rows[0].keys()) if csv_rows else []
        with open(out_csv, "w", newline="", encoding="utf-8") as f:
          writer = csv.DictWriter(f, fieldnames=fieldnames)
          writer.writeheader()
          writer.writerows(csv_rows)
        arcpy.AddMessage(f"Exported site sizing CSV: {out_csv}")

    except Exception as ex:
      arcpy.AddError(f"SingleScenarioSizingTool failed: {ex}")
      arcpy.AddError(traceback.format_exc())
      raise