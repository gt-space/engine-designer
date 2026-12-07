import numpy as np
from scipy.interpolate import PchipInterpolator
from pathlib import Path
import EngineParameters as ep
from Functions.CoolantProperties import get_coolant_h, get_coolant_props
import Functions.Structural as st
import Optimization.ManifoldOptimization as opt

#Get the geometry data from cooling channels and Contour
def extractManifoldChannelInterface(contour, channel, coolant_flow=None):
    N_ch = channel["N_ch"]
    L_channel = float(np.sum(contour["ds"]))
    A_ch_avg = float(np.mean(channel["A_ch"]))
    Dh_ch_avg = float(np.mean(channel["Dh"]))
    
    # Manifold sits at the nozzle exit (index -1 of contour and channel arrays)
    R_manifold = float(contour["r"][-1] + channel["tw"][-1] + channel["h_ch"][-1])
    z_manifold = float(contour["z"][-1])
    A_ch_inlet = float(channel["A_ch"][-1])
    
    
    if coolant_flow is not None:
        dP_ch_actual = float(coolant_flow["P_cool"][-1] - coolant_flow["P_cool"][0])
        mdot_ch_nom = ep.mdot_fuel / N_ch
        P_in_ch = float(coolant_flow["P_cool"][-1])
        h_in = get_coolant_h(ep.T_cool_in, P_in_ch)
        rho_in = get_coolant_props(P_in_ch, h_in)["rho"]
        V_avg = mdot_ch_nom / (rho_in * A_ch_avg)
        f_equiv = dP_ch_actual / ((L_channel / Dh_ch_avg) * 0.5 * rho_in * V_avg**2)
    else:
        f_equiv = 0.022

    return {
        "N_channels": int(N_ch),
        "R_manifold": R_manifold,
        "z_manifold": z_manifold,
        "A_ch_inlet": A_ch_inlet,
        "A_channel_avg": A_ch_avg,
        "Dh_channel": Dh_ch_avg,
        "L_channel": L_channel,
        "f_channel": float(np.clip(f_equiv, 0.005, 0.25))
    }

#Sets Manifold Limits based on contour and structural properties
def setManifoldSizeLimitsFromContour(contour, channel=None, max_outer_radius_ratio=1.35, min_mfg_radius=0.0015):
    r_array = contour["r"]
    r_max_contour = float(np.max(r_array))
    r_at_manifold = float(r_array[-1])
    
    max_outer_envelope_radius = r_max_contour * max_outer_radius_ratio
    max_radial_protrusion = max(max_outer_envelope_radius - r_at_manifold, 0.015)
    mat = ep.ENGINE_CONFIG.shell_material
    sigma_y = st.queryMatPropArray(mat, "yield_strength", ep.T_cool_in, fallback_val=450e6)
    rho_mat = float(mat.get("density"))
    return {
        "yield_strength": float(sigma_y),
        "rho_material": rho_mat,
        "safety_factor": ep.SF_structural,
        "t_min_mfg": ep.t_shell_min_mfg,
        "r_min_mfg": min_mfg_radius,
        "max_radial_envelope": max_radial_protrusion
    }

#Load fuel coolant mdot and fluid props
def loadEngineCoolantParameters(coolant_flow=None, mdot_override=None):
    mdot_fuel = mdot_override if mdot_override is not None else ep.mdot_fuel
    
    d_feed_pipe = getattr(ep, "d_feed_pipe", 0.75 * 0.0254)
    A_feed_pipe = 0.25 * np.pi * d_feed_pipe**2
    
    if coolant_flow is not None:
        P_ch_inlet = float(coolant_flow["P_cool"][-1])
        P_inlet_guess = P_ch_inlet * 1.05
    else:
        P_inlet_guess = ep.P_cool_out_desired * 1.35
        
    h_in = get_coolant_h(ep.T_cool_in, P_inlet_guess)
    props = get_coolant_props(P_inlet_guess, h_in)
    
    return {
        "mdot_total": float(mdot_fuel),
        "rho": float(props["rho"]),
        "mu": float(props["mu"]),
        "roughness": float(ep.channel_roughness),
        "A_feed_pipe": float(A_feed_pipe),
        "P_inlet_guess": float(P_inlet_guess),
        "P_collector_exit": float(ep.P_cool_out_desired)
    }

#Returns numbers for CAD geometry
def build3DCADManifoldLoft(opt_results, channel_geom, n_cad_angles=361, n_section_pts=64,
                           shape="semicircular", flat_orientation="wall"):
    theta_opt_rad = opt_results["theta_stations_rad"]
    r_opt = opt_results["r_manifold_profile"]
    t_opt = opt_results["t_wall_profile"]

    R_base = channel_geom["R_manifold"]
    z_exit = channel_geom["z_manifold"]

    r_spline = PchipInterpolator(theta_opt_rad, r_opt)
    t_spline = PchipInterpolator(theta_opt_rad, t_opt)

    theta_full = np.linspace(-np.pi, np.pi, n_cad_angles)
    abs_theta = np.abs(theta_full)

    r_inner_full = r_spline(abs_theta)
    t_wall_full = t_spline(abs_theta)
    r_outer_full = r_inner_full + t_wall_full

    if shape == "semicircular":
        if flat_orientation == "wall":
            # Flat sits on the outer nozzle wall (R_base), shifted upstream behind the exit lip
            R_centerline = np.full_like(theta_full, R_base)
            z_base = z_exit - np.max(r_outer_full)
            phi = np.linspace(-0.5 * np.pi, 0.5 * np.pi, n_section_pts)  # Dome bulges radially outward (+R)
        elif flat_orientation == "aft":
            # Flat sits flush on the aft nozzle exit face (z_exit), dome bulges aft (+Z)
            R_centerline = R_base + r_outer_full
            z_base = z_exit
            phi = np.linspace(0.0, np.pi, n_section_pts)  # Dome bulges aft (+Z)
        else:
            raise ValueError("flat_orientation must be 'wall' or 'aft'")
    else:
        R_centerline = R_base + r_outer_full
        z_base = z_exit - np.max(r_outer_full)
        phi = np.linspace(0.0, 2.0 * np.pi, n_section_pts)

    X_center = R_centerline * np.cos(theta_full)
    Y_center = R_centerline * np.sin(theta_full)
    Z_center = np.full_like(theta_full, z_base)

    THETA, PHI = np.meshgrid(theta_full, phi, indexing="ij")
    R_IN = r_inner_full[:, np.newaxis]
    R_OUT = r_outer_full[:, np.newaxis]
    R_CEN = R_centerline[:, np.newaxis]

    X_inner = (R_CEN + R_IN * np.cos(PHI)) * np.cos(THETA)
    Y_inner = (R_CEN + R_IN * np.cos(PHI)) * np.sin(THETA)
    Z_inner = z_base + R_IN * np.sin(PHI)

    X_outer = (R_CEN + R_OUT * np.cos(PHI)) * np.cos(THETA)
    Y_outer = (R_CEN + R_OUT * np.cos(PHI)) * np.sin(THETA)
    Z_outer = z_base + R_OUT * np.sin(PHI)

    return {
        "shape": shape,
        "flat_orientation": flat_orientation,
        "theta_full_deg": np.degrees(theta_full),
        "theta_full_rad": theta_full,
        "r_inner_full_m": r_inner_full,
        "r_outer_full_m": r_outer_full,
        "t_wall_full_m": t_wall_full,
        "R_centerline_m": R_centerline,
        "centerline_xyz": np.column_stack((X_center, Y_center, Z_center)),
        "mesh_inner": (X_inner, Y_inner, Z_inner),
        "mesh_outer": (X_outer, Y_outer, Z_outer)
    }


def exportManifoldGeometryToTXT(cad_data, opt_results, filename=None, station_step_deg=30):
    geometry_dir = Path(__file__).resolve().parent
    if filename is None:
        table_path = geometry_dir / "Manifold_CAD_Loft_Table.txt"
    else:
        table_path = Path(filename)
        if not table_path.is_absolute():
            table_path = geometry_dir / table_path.name

    table_path.parent.mkdir(parents=True, exist_ok=True)
    curve_path = table_path.parent / "SW_Manifold_Centerline_Half.txt"

    shape = cad_data.get("shape", "circular")
    theta_deg = cad_data["theta_full_deg"]

    # Remap (X, Y, Z) -> (Axial_Z, Radial_X, Radial_Y) to match the DXF engine's X-axis
    raw_xyz_mm = cad_data["centerline_xyz"] * 1e3
    xyz_mm = np.column_stack((raw_xyz_mm[:, 2], raw_xyz_mm[:, 0], raw_xyz_mm[:, 1]))

    r_in_mm = cad_data["r_inner_full_m"] * 1e3
    r_out_mm = cad_data["r_outer_full_m"] * 1e3
    t_mm = cad_data["t_wall_full_m"] * 1e3
    area_mm2 = (0.5 * np.pi * r_in_mm**2) if shape == "semicircular" else (np.pi * r_in_mm**2)

    # 1. Headerless 3-column (X, Y, Z) tab-delimited curve for SolidWorks (0° to 180° half-ring)
    half_mask = theta_deg >= -1e-6
    np.savetxt(str(curve_path), xyz_mm[half_mask], fmt="%.5f", delimiter="\t")

    # 2. Tab-delimited loft table (.txt)
    if shape == "semicircular":
        col_header = (
            "Theta_deg\tX_mm\tY_mm\tmm\t"
            "Outer_Flat_Width_mm\tOuter_Dome_Radius_mm\tWall_Thickness_mm\tFlow_Area_mm2"
        )
        col5, col6 = 2.0 * r_out_mm, r_out_mm
    else:
        col_header = (
            "Theta_deg\tCenterline_X_mm\tCenterline_Y_mm\tCenterline_Z_mm\t"
            "Inner_Dia_mm\tOuter_Dia_mm\tWall_Thickness_mm\tFlow_Area_mm2"
        )
        col5, col6 = 2.0 * r_in_mm, 2.0 * r_out_mm

    header = (
        f"Optimized Single-Inlet Regen Manifold Loft Table ({shape}, flat={cad_data.get('flat_orientation', 'wall')}) | "
        f"Optimal Inlet Wye Half-Angle: {opt_results['inlet_angle_deg']:.2f} deg | "
        f"Maldistribution: {opt_results['maldistribution_pct']:.3f}%\n"
        + col_header
    )

    if station_step_deg is not None:
        nearest_station = np.round(theta_deg / station_step_deg) * station_step_deg
        idx = half_mask & np.isclose(theta_deg, nearest_station, atol=1e-4)
    else:
        idx = np.ones_like(theta_deg, dtype=bool)

    table = np.column_stack((
        theta_deg[idx],
        xyz_mm[idx, 0],
        xyz_mm[idx, 1],
        xyz_mm[idx, 2],
        col5[idx],
        col6[idx],
        t_mm[idx],
        area_mm2[idx],
    ))

    np.savetxt(str(table_path), table, delimiter="\t", header=header, comments="# ", fmt="%.5f")
    print(f"[Geometry] Saved SolidWorks Manifold Centerline TXT to: {curve_path}")
    print(f"[Geometry] Saved Manifold CAD Loft Table TXT to: {table_path}")