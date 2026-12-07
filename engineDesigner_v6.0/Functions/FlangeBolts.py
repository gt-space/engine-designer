import math
import numpy as np
from pathlib import Path

PSI_TO_PA = 6894.75729
IN_TO_MM = 25.4

# Standard Fastener Catalog:
# name: (d_nom_mm, At_mm2, d_hole_mm, d_washer_mm, d_socket_mm, pitch_mm)
BOLT_CATALOG = {
    "M6 x 1.0":     ( 6.000,  20.1,  6.6, 12.0, 14.5, 1.000),
    "M8 x 1.25":    ( 8.000,  36.6,  9.0, 16.0, 19.0, 1.250),
    "M10 x 1.5":    (10.000,  58.0, 11.0, 20.0, 23.0, 1.500),
    "M12 x 1.75":   (12.000,  84.3, 13.5, 24.0, 27.5, 1.750),
    "M14 x 2.0":    (14.000, 115.0, 15.5, 28.0, 31.5, 2.000),
    "M16 x 2.0":    (16.000, 157.0, 17.5, 30.0, 35.0, 2.000),
    "1/4-28 UNF":   ( 6.350,  23.5,  7.0, 12.7, 15.5, 0.907),
    "5/16-24 UNF":  ( 7.938,  37.4,  8.7, 15.9, 19.0, 1.058),
    "3/8-24 UNF":   ( 9.525,  56.6, 10.3, 19.1, 22.5, 1.058),
    "7/16-20 UNF":  (11.113,  76.6, 11.9, 22.2, 26.0, 1.270),
    "1/2-20 UNF":   (12.700, 103.2, 13.5, 25.4, 29.5, 1.270),
}

# Bolt Material Grades: name -> (Sy_MPa, Sp_MPa, Su_MPa)
BOLT_MATERIALS = {
    "A286":       ( 655.0, 585.0,  896.0),
    "Inconel718": (1034.0, 930.0, 1241.0),
    "Class12.9":  (1100.0, 970.0, 1220.0),
    "Grade8":     ( 896.0, 827.0, 1034.0),
    "316SS":      ( 450.0, 400.0,  700.0),
}


def sizeFlangeForBolt(
    bolt_name,
    r_shell_out_mm,
    D_seal_hot_mm,
    P_hot_Pa,
    D_seal_cool_mm=None,
    P_cool_Pa=0.0,
    F_ext_N=0.0,
    Sy_flange_MPa=190.0,
    rho_flange_kg_m3=8890.0,
    bolt_material="A286",
    SF_struct=2.0,
    SF_sep=1.5,
    preload_frac=0.75,
    C_stiff=0.25,
    r_fillet_mm=4.0,
    rad_clear_mm=2.5,
    groove_w_mm=4.8,
    groove_d_mm=2.8,
    lig_min_mm=3.5,
    K_torque=0.18,
    f_oring_N_mm=3.5,
    is_tapped=False,
):
    """Sizes a single bolted flange joint for a specified standard fastener."""
    d, At, d_hole, d_w, d_sock, pitch = BOLT_CATALOG[bolt_name]
    Sy_bolt, Sp_bolt, _ = BOLT_MATERIALS[bolt_material]

    P_hot_MPa = P_hot_Pa / 1e6
    P_cool_MPa = P_cool_Pa / 1e6
    if D_seal_cool_mm is None:
        D_seal_cool_mm = D_seal_hot_mm

    # 1. Total axial separating load (Hot gas + Coolant annulus + O-ring squeeze + External)
    A_hot = 0.25 * math.pi * D_seal_hot_mm**2
    A_cool = max(0.0, 0.25 * math.pi * (D_seal_cool_mm**2 - D_seal_hot_mm**2))
    F_pressure_N = P_hot_MPa * A_hot + P_cool_MPa * A_cool
    F_oring_N = f_oring_N_mm * math.pi * D_seal_hot_mm + (
        f_oring_N_mm * math.pi * D_seal_cool_mm if A_cool > 0.0 else 0.0
    )
    F_sep_N = F_pressure_N + F_oring_N + F_ext_N

    # 2. Bolt preload & minimum Bolt Circle Diameter (BCD)
    F_i_N = preload_frac * Sp_bolt * At
    D_seal_outer = max(D_seal_hot_mm, D_seal_cool_mm)

    R_bcd_wall = r_shell_out_mm + r_fillet_mm + 0.5 * d_sock + rad_clear_mm
    R_bcd_seal = 0.5 * D_seal_outer + 0.5 * groove_w_mm + lig_min_mm + 0.5 * d_hole
    R_bcd = math.ceil(max(R_bcd_wall, R_bcd_seal))
    BCD_mm = 2.0 * R_bcd

    # 3. Minimum bolt count (gapping/separation, yield, max 6*d O-ring clamping pitch)
    Nb_sep = math.ceil((SF_sep * (1.0 - C_stiff) * F_sep_N) / F_i_N)
    Nb_yield = math.ceil((SF_struct * F_sep_N) / (Sy_bolt * At))
    Nb_max_pitch = math.ceil((math.pi * BCD_mm) / (6.0 * d))
    Nb_raw = max(Nb_sep, Nb_yield, Nb_max_pitch, 8)
    N_bolts = Nb_raw if Nb_raw % 2 == 0 else Nb_raw + 1

    # 4. Spacing, edge distance, and Flange OD
    arc_pitch_mm = math.pi * BCD_mm / N_bolts
    chord_pitch_mm = BCD_mm * math.sin(math.pi / N_bolts)
    min_pitch_mm = max(2.5 * d, d_sock + 3.0)
    edge_dist_mm = math.ceil(max(1.5 * d, 0.5 * d_w + 2.0) * 2.0) / 2.0
    Flange_OD_mm = BCD_mm + 2.0 * edge_dist_mm
    radial_offset_mm = R_bcd - r_shell_out_mm

    # 5. Flange thickness (bending at hub root, shear tear-out, minimum engagement/stiffness)
    sigma_allow = Sy_flange_MPa / SF_struct
    F_design_flange = max(SF_struct * F_sep_N, N_bolts * F_i_N)
    M_f = F_design_flange * radial_offset_mm  # N*mm
    t_bend = math.sqrt((6.0 * M_f) / (2.0 * math.pi * r_shell_out_mm * sigma_allow))
    t_shear = F_design_flange / (2.0 * math.pi * r_shell_out_mm * 0.577 * sigma_allow)
    t_min = (2.0 * d + 3.0) if is_tapped else max(1.25 * d, groove_d_mm + 5.0)
    t_flange_mm = math.ceil(max(t_bend, t_shear, t_min) * 2.0) / 2.0

    # 6. Torque, safety factors, and single-flange ring mass
    torque_Nm = K_torque * F_i_N * (d / 1000.0)
    SF_sep_actual = (N_bolts * F_i_N) / ((1.0 - C_stiff) * F_sep_N)
    SF_yield_actual = (N_bolts * Sy_bolt * At) / F_sep_N
    ring_area_mm2 = math.pi * ((0.5 * Flange_OD_mm)**2 - r_shell_out_mm**2) - N_bolts * (0.25 * math.pi * d_hole**2)
    flange_mass_kg = rho_flange_kg_m3 * ring_area_mm2 * t_flange_mm * 1e-9

    valid = (arc_pitch_mm >= min_pitch_mm) and (SF_sep_actual >= SF_sep) and (SF_yield_actual >= SF_struct)

    return {
        "bolt_size": bolt_name,
        "d_nom_mm": d,
        "d_hole_mm": d_hole,
        "N_bolts": N_bolts,
        "BCD_mm": BCD_mm,
        "Flange_OD_mm": Flange_OD_mm,
        "t_flange_mm": t_flange_mm,
        "radial_wall_to_bolt_mm": radial_offset_mm,
        "edge_dist_mm": edge_dist_mm,
        "arc_pitch_mm": arc_pitch_mm,
        "chord_pitch_mm": chord_pitch_mm,
        "min_pitch_mm": min_pitch_mm,
        "F_sep_N": F_sep_N,
        "F_preload_per_bolt_N": F_i_N,
        "torque_Nm": torque_Nm,
        "SF_sep_actual": SF_sep_actual,
        "SF_yield_actual": SF_yield_actual,
        "flange_mass_kg": flange_mass_kg,
        "valid": valid,
    }


def recommendBestFlange(system="metric", **kwargs):
    """Evaluates all bolts in the chosen unit system and recommends the lightest valid design."""
    candidates = []
    for bname in BOLT_CATALOG:
        is_metric = bname.startswith("M")
        if system == "metric" and not is_metric:
            continue
        if system == "inch" and is_metric:
            continue
        res = sizeFlangeForBolt(bname, **kwargs)
        candidates.append(res)

    valid_cands = [c for c in candidates if c["valid"] and c["d_nom_mm"] >= 7.5]
    if not valid_cands:
        valid_cands = [c for c in candidates if c["valid"]]
    best = min(valid_cands, key=lambda x: x["flange_mass_kg"]) if valid_cands else candidates[0]
    return best, candidates


def designEngineFlanges(
    contour,
    hot_gas,
    coolant_flow,
    shell_geom,
    split_z_frac=0.50,
    bolt_system="metric",
    bolt_material="A286",
    Sy_flange_MPa=190.0,
    rho_flange_kg_m3=8890.0,
    SF_struct=2.0,
    F_ext_mid_N=5000.0,
    coolant_crosses_mid=True,
    export_txt_path=None,
):
    """
    Drop-in function for engineDesigner_v6.0/main.py.
    Automatically extracts local radii & pressures at:
      1) Top Injector Flange (station index 0)
      2) Mid-Engine Split Flange (station at split_z_frac along contour['z'])
    """
    z = contour["z"]
    r_gas = contour["r"]
    r_shell_out = shell_geom["r_shell_outer"]

    # 1. Top Injector Flange (index 0)
    idx_top = 0
    r_gas_top_mm = float(r_gas[idx_top] * 1e3)
    r_shell_top_mm = float(r_shell_out[idx_top] * 1e3)
    P_hot_top_Pa = float(hot_gas["P"][idx_top])
    P_cool_top_Pa = float(coolant_flow["P_cool"][idx_top])

    top_best, top_all = recommendBestFlange(
        system=bolt_system,
        r_shell_out_mm=r_shell_top_mm,
        D_seal_hot_mm=2.0 * (r_gas_top_mm + 3.5),
        P_hot_Pa=P_hot_top_Pa,
        D_seal_cool_mm=2.0 * (r_shell_top_mm + 1.5),
        P_cool_Pa=P_cool_top_Pa,
        F_ext_N=0.0,
        Sy_flange_MPa=Sy_flange_MPa,
        rho_flange_kg_m3=rho_flange_kg_m3,
        bolt_material=bolt_material,
        SF_struct=SF_struct,
    )

    # 2. Mid-Engine Split Flange
    z_split = z[0] + split_z_frac * (z[-1] - z[0])
    idx_mid = int(np.argmin(np.abs(z - z_split)))
    r_gas_mid_mm = float(r_gas[idx_mid] * 1e3)
    r_shell_mid_mm = float(r_shell_out[idx_mid] * 1e3)
    P_hot_mid_Pa = float(hot_gas["P"][idx_mid])
    P_cool_mid_Pa = float(coolant_flow["P_cool"][idx_mid]) if coolant_crosses_mid else 0.0

    mid_best, mid_all = recommendBestFlange(
        system=bolt_system,
        r_shell_out_mm=r_shell_mid_mm,
        D_seal_hot_mm=2.0 * (r_gas_mid_mm + 3.5),
        P_hot_Pa=P_hot_mid_Pa,
        D_seal_cool_mm=2.0 * (r_shell_mid_mm + 1.5) if coolant_crosses_mid else 2.0 * (r_gas_mid_mm + 3.5),
        P_cool_Pa=P_cool_mid_Pa,
        F_ext_N=F_ext_mid_N,
        Sy_flange_MPa=Sy_flange_MPa,
        rho_flange_kg_m3=rho_flange_kg_m3,
        bolt_material=bolt_material,
        SF_struct=SF_struct,
    )

    summary_lines = [
        "=================================================================",
        "   REGEN ENGINE BOLTED FLANGE & FASTENER SIZING SUMMARY",
        "=================================================================",
    ]
    for label, res, z_m in [
        ("TOP INJECTOR FLANGE", top_best, z[idx_top]),
        (f"MID-ENGINE SPLIT FLANGE (z_frac={split_z_frac:.2f})", mid_best, z[idx_mid]),
    ]:
        summary_lines.extend([
            f"\n[{label}]  Axial Station Z = {z_m*1e3:.2f} mm",
            f"  Recommended Bolt:         {res['bolt_size']} ({bolt_material})",
            f"  Number of Bolts (N_b):    {res['N_bolts']}",
            f"  Clearance Hole Dia:       {res['d_hole_mm']:.1f} mm",
            f"  Bolt Circle Dia (BCD):    {res['BCD_mm']:.1f} mm",
            f"  Flange Outer Dia (OD):    {res['Flange_OD_mm']:.1f} mm",
            f"  Flange Thickness (t_f):   {res['t_flange_mm']:.1f} mm (per flange half)",
            f"  Radial Offset (Wall->CL): {res['radial_wall_to_bolt_mm']:.1f} mm",
            f"  Outer Edge Distance:      {res['edge_dist_mm']:.1f} mm",
            f"  Bolt Arc / Chord Pitch:   {res['arc_pitch_mm']:.1f} mm / {res['chord_pitch_mm']:.1f} mm",
            f"  Install Torque per Bolt:  {res['torque_Nm']:.1f} N*m",
            f"  Separating Load (F_sep):  {res['F_sep_N']/1e3:.2f} kN",
            f"  Actual SF (Sep / Yield):  {res['SF_sep_actual']:.2f} / {res['SF_yield_actual']:.2f}",
            f"  Est. Flange Ring Mass:    {res['flange_mass_kg']:.2f} kg (single half)",
        ])

    report = "\n".join(summary_lines)
    print(report)

    if export_txt_path is not None:
        Path(export_txt_path).write_text(report, encoding="utf-8")

    return {"top": top_best, "top_all": top_all, "mid": mid_best, "mid_all": mid_all}


if __name__ == "__main__":
    # Standalone test using EngineParameters.py baseline values
    top_best, _ = recommendBestFlange(
        system="metric",
        r_shell_out_mm=111.5,
        D_seal_hot_mm=215.0,
        P_hot_Pa=255.26 * PSI_TO_PA,
        D_seal_cool_mm=226.0,
        P_cool_Pa=314.0 * PSI_TO_PA,
        F_ext_N=0.0,
    )
    mid_best, _ = recommendBestFlange(
        system="metric",
        r_shell_out_mm=77.5,
        D_seal_hot_mm=147.0,
        P_hot_Pa=220.0 * PSI_TO_PA,
        D_seal_cool_mm=158.0,
        P_cool_Pa=360.0 * PSI_TO_PA,
        F_ext_N=5000.0,
    )
    print("Standalone Top Injector Recommendation:", top_best["bolt_size"], "x", top_best["N_bolts"],
          f"| BCD={top_best['BCD_mm']} mm | OD={top_best['Flange_OD_mm']} mm | t_f={top_best['t_flange_mm']} mm")
    print("Standalone Mid-Engine Recommendation:  ", mid_best["bolt_size"], "x", mid_best["N_bolts"],
          f"| BCD={mid_best['BCD_mm']} mm | OD={mid_best['Flange_OD_mm']} mm | t_f={mid_best['t_flange_mm']} mm")