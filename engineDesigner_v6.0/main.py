import json
import numpy as np
from pathlib import Path
from EngineParameters import *
from Optimization.ContourOptimization import setContourWeights, setContourBounds, optimizeContour
from Optimization import ManifoldOptimization, LinerShellOptimization
from Geometry import Contour, CoolingChannel, Manifold, LinerShell
from Functions import FlangeBolts
from Functions.Structural import queryMatPropArray
from Solvers import HotGasFlowSolver, ChannelSolver, StructuralSolver
from Outputs import Geometry as PlotGeometry, HotGasFlow, ChannelPerformance, ManifoldPerformance, Structural

import matplotlib.pyplot as plt

# Set True to load Results/engine_results.json and skip re-running all solvers/optimizers
USE_CACHED_RESULTS = False


def _to_json_safe(obj):
    """Recursively converts NumPy arrays, scalars, Paths, and matprotlib materials to JSON-safe types."""
    if isinstance(obj, dict):
        return {str(k): _to_json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_json_safe(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    if hasattr(obj, "name") and hasattr(obj, "get"):  # matprotlib Material object
        return str(obj.name)
    return obj


def _lists_to_arrays(obj):
    """Recursively converts numeric lists back to NumPy arrays for plotting/export."""
    if isinstance(obj, dict):
        return {k: _lists_to_arrays(v) for k, v in obj.items()}
    if isinstance(obj, list) and len(obj) > 0 and isinstance(obj[0], (int, float, list)):
        try:
            return np.array(obj)
        except Exception:
            return obj
    return obj


def saveResultsToJSON(filepath, payload):
    filepath = Path(filepath)
    filepath.parent.mkdir(parents=True, exist_ok=True)
    with open(filepath, "w", encoding="utf-8") as f:
        json.dump(_to_json_safe(payload), f, indent=2)
    print(f"[Results] Saved full run results to: {filepath}")


def loadResultsFromJSON(filepath):
    with open(filepath, "r", encoding="utf-8") as f:
        raw = json.load(f)
    print(f"[Results] Loaded cached results from: {filepath}")
    return _lists_to_arrays(raw)


# Exports 3-column (X=Axial_Z, Y=Radial_R, Z=0 in mm) headerless curve files for SolidWorks Front Plane
def exportSolidWorksCurveFiles(contour, liner_geom, shell_geom):
    geometry_dir = Path(__file__).resolve().parent / "Geometry"
    geometry_dir.mkdir(parents=True, exist_ok=True)

    z_mm = contour["z"] * 1e3
    zeros = np.zeros_like(z_mm)

    curves = {
        geometry_dir / "SW_Curve_1_HotGas_Inner.txt": contour["r"] * 1e3,
        geometry_dir / "SW_Curve_2_Channel_Floor.txt": liner_geom["r_liner_outer"] * 1e3,
        geometry_dir / "SW_Curve_3_Channel_Roof_Shell_Inner.txt": shell_geom["r_shell_inner"] * 1e3,
        geometry_dir / "SW_Curve_4_Outer_Shell_Wall.txt": shell_geom["r_shell_outer"] * 1e3,
    }

    for filepath, r_mm in curves.items():
        xyz_pts = np.column_stack((z_mm, r_mm, zeros))
        np.savetxt(str(filepath), xyz_pts, fmt="%.5f", delimiter="\t")
    print(f"[Geometry] Saved 4 SolidWorks XYZ Curve files (X=Z, Y=R, Z=0) to {geometry_dir}")


def main():
    base_dir = Path(__file__).resolve().parent
    results_json_path = base_dir / "Results" / "engine_results.json"

    if USE_CACHED_RESULTS and results_json_path.exists():
        cached = loadResultsFromJSON(results_json_path)
        contour = cached["contour"]
        hot_gas = cached["hot_gas"]
        channel = cached["channel"]
        coolant_flow = cached["coolant_flow"]
        struct_results = cached["struct_results"]
        manifold_opt = cached["manifold_opt"]
        manifold_channel_geom = cached["manifold_channel_geom"]
        flange_results = cached["flange_results"]
        N_ch = int(channel["N_ch"])
        w_t = float(cached["summary"]["throat_channel_width_mm"]) / 1000.0
        cad_loft = Manifold.build3DCADManifoldLoft(
            manifold_opt, manifold_channel_geom, shape="semicircular", flat_orientation="wall"
        )
    else:
        # 1. Run contour optimization
        weights = setContourWeights()
        bounds = setContourBounds()
        optimizeContour(weights, bounds)

        # 2. Get engine contour
        N = 240
        contour = Contour.getCurrentContour(N, smooth=True)

        # 3. Get hot gas flow
        hot_gas = HotGasFlowSolver.getHotGasFlow(contour)

        # 4. Selected cooling channel geometry
        N_ch = 90
        w_t = 1.05e-3       # throat channel width [m]
        AR_t = 2.6          # throat aspect ratio
        C_chamber = 2.0     # chamber width / throat width
        C_exit = 1.6        # exit width / throat width

        channel = CoolingChannel.getCoolingChannelGeometryFromPoints(
            contour, N_ch, w_t, AR_t, C_chamber, C_exit
        )

        # 5. Solve initial coolant flow + coupled Smooth Liner & Outer Shell Thicknesses
        coolant_flow_init = ChannelSolver.CoolantChannelSolver(
            T_cool_in, contour, channel, hot_gas
        )

        struct_results = LinerShellOptimization.optimizeLinerAndShellProfiles(
            contour, channel, hot_gas, coolant_flow_init,
            liner_material=liner_material_name,
            shell_material=shell_material_name
        )

        # Use updated channel (with variable priority liner thickness tw) and updated coolant flow
        channel = struct_results["channel_updated"]
        coolant_flow = struct_results["coolant_flow_updated"]

        # 6. Optimize Single-Inlet Tapered Manifold coupled to ChannelSolver results
        manifold_channel_geom = Manifold.extractManifoldChannelInterface(contour, channel, coolant_flow)
        manifold_struct_params = Manifold.setManifoldSizeLimitsFromContour(contour, channel)
        manifold_engine_params = Manifold.loadEngineCoolantParameters(coolant_flow)

        manifold_opt = ManifoldOptimization.optimizeManifold(
            engine_params=manifold_engine_params,
            channel_geom=manifold_channel_geom,
            struct_params=manifold_struct_params,
            n_ctrl=5,
            shape="semicircular",
            max_iter=50
        )

        cad_loft = Manifold.build3DCADManifoldLoft(
            manifold_opt, manifold_channel_geom, shape="semicircular", flat_orientation="wall"
        )

        # 7. Size Top Injector Flange & Mid-Engine Split Flange
        shell_mat = struct_results["shell"]["material"]
        Sy_flange_MPa = float(queryMatPropArray(shell_mat, "yield_strength", T_cool_in, fallback_val=190e6)) / 1e6
        rho_flange_kg_m3 = float(shell_mat.get("density"))

        flange_results = FlangeBolts.designEngineFlanges(
            contour=contour,
            hot_gas=hot_gas,
            coolant_flow=coolant_flow,
            shell_geom=struct_results["shell"],
            split_z_frac=0.50,              # Halfway split station (0.0 = injector, 1.0 = exit)
            bolt_system="metric",           # "metric" or "inch"
            bolt_material="A286",           # "A286", "Inconel718", "Class12.9", "Grade8", or "316SS"
            Sy_flange_MPa=Sy_flange_MPa,
            rho_flange_kg_m3=rho_flange_kg_m3,
            SF_struct=SF_structural,
            F_ext_mid_N=5000.0,
            coolant_crosses_mid=True,       # Set False if coolant does not cross the mid-split face
            export_txt_path=base_dir / "Geometry" / "Flange_Bolt_Sizing.txt"
        )

    # Export Full Liner + Channel + Outer Shell CAD Table, XYZ Curves, DXF Sketches, and Manifold TXT
    LinerShell.exportLinerShellCADToCSV(
        contour, channel, struct_results["liner"], struct_results["shell"]
    )
    exportSolidWorksCurveFiles(contour, struct_results["liner"], struct_results["shell"])
    Contour.exportContourToSolidWorksDXF(
        contour, shell_geom=struct_results["shell"], units="mm"
    )
    Contour.exportInnerContourOnlyDXF(contour, units="mm")
    Manifold.exportManifoldGeometryToTXT(cad_loft, manifold_opt, station_step_deg=30)

    # 8. Compute & print key performance values
    dP = float(coolant_flow["P_cool"][-1] - coolant_flow["P_cool"][0])
    dP_psi = dP * 0.000145038
    max_Twg = float(np.max(coolant_flow["Twg"]))
    throat_index = int(contour["throat_index"])
    top_f = flange_results["top"]
    mid_f = flange_results["mid"]

    summary = {
        "N_channels": int(N_ch),
        "throat_channel_width_mm": float(w_t * 1000.0),
        "throat_channel_height_mm": float(channel["h_ch"][throat_index] * 1000.0),
        "liner_thickness_throat_mm": float(channel["tw"][throat_index] * 1000.0),
        "liner_governing_mode_throat": str(struct_results["liner"]["governing_mode"][throat_index]),
        "liner_thickness_max_mm": float(np.max(channel["tw"]) * 1000.0),
        "outer_shell_throat_mm": float(struct_results["shell"]["t_shell_selected"][throat_index] * 1000.0),
        "outer_shell_governing_mode_throat": str(struct_results["shell"]["governing_mode"][throat_index]),
        "outer_shell_max_mm": float(np.max(struct_results["shell"]["t_shell_selected"]) * 1000.0),
        "total_chamber_metal_mass_kg": float(struct_results["mass_total_chamber_kg"]),
        "channel_pressure_drop_psi": float(dP_psi),
        "max_Twg_K": float(max_Twg),
        "manifold_inlet_split_angle_deg": float(manifold_opt["inlet_angle_deg"]),
        "manifold_inlet_inner_radius_mm": float(manifold_opt["r_manifold_profile"][0] * 1e3),
        "manifold_180_end_radius_mm": float(manifold_opt["r_manifold_profile"][-1] * 1e3),
        "channel_flow_maldistribution_pct": float(manifold_opt["maldistribution_pct"]),
        "total_feed_in_pressure_req_psi": float(manifold_opt["P_inlet_required_Pa"] * 0.000145038),
        "top_injector_flange": top_f,
        "mid_engine_split_flange": mid_f,
    }

    # Save full results JSON (skip overwriting if we just loaded from it)
    if not (USE_CACHED_RESULTS and results_json_path.exists()):
        saveResultsToJSON(results_json_path, {
            "summary": summary,
            "contour": contour,
            "hot_gas": hot_gas,
            "channel": channel,
            "coolant_flow": coolant_flow,
            "struct_results": struct_results,
            "manifold_channel_geom": manifold_channel_geom,
            "manifold_opt": manifold_opt,
            "flange_results": flange_results,
        })

    print("\nSelected Cooling Channel, Liner, Shell, Manifold & Flange Summary")
    print("-----------------------------------------------------------------")
    print(f"Number of channels:          {summary['N_channels']}")
    print(f"Throat channel width:        {summary['throat_channel_width_mm']:.3f} mm")
    print(f"Throat channel height:       {summary['throat_channel_height_mm']:.3f} mm")
    print(f"Liner thickness (throat):    {summary['liner_thickness_throat_mm']:.3f} mm ({summary['liner_governing_mode_throat']})")
    print(f"Liner thickness (max):       {summary['liner_thickness_max_mm']:.3f} mm")
    print(f"Outer Shell (throat):        {summary['outer_shell_throat_mm']:.3f} mm ({summary['outer_shell_governing_mode_throat']})")
    print(f"Outer Shell (max):           {summary['outer_shell_max_mm']:.3f} mm")
    print(f"Total Chamber Metal Mass:    {summary['total_chamber_metal_mass_kg']:.2f} kg")
    print(f"Channel pressure drop:       {summary['channel_pressure_drop_psi']:.2f} psi")
    print(f"Maximum Twg:                 {summary['max_Twg_K']:.1f} K")
    print(f"Manifold Inlet Split Angle:  {summary['manifold_inlet_split_angle_deg']:.2f} deg")
    print(f"Manifold Inlet Inner Radius: {summary['manifold_inlet_inner_radius_mm']:.2f} mm")
    print(f"Manifold 180° End Radius:    {summary['manifold_180_end_radius_mm']:.2f} mm")
    print(f"Channel Flow Maldistribution:{summary['channel_flow_maldistribution_pct']:.3f} %")
    print(f"Total Feed In Pressure Req:  {summary['total_feed_in_pressure_req_psi']:.2f} psi")
    print(f"Top Injector Flange:         {top_f['N_bolts']}x {top_f['bolt_size']} | BCD={top_f['BCD_mm']:.1f} mm | OD={top_f['Flange_OD_mm']:.1f} mm | t_f={top_f['t_flange_mm']:.1f} mm")
    print(f"Mid-Engine Split Flange:     {mid_f['N_bolts']}x {mid_f['bolt_size']} | BCD={mid_f['BCD_mm']:.1f} mm | OD={mid_f['Flange_OD_mm']:.1f} mm | t_f={mid_f['t_flange_mm']:.1f} mm")

    # 9. Plot and save all outputs
    plots_dir = base_dir / "Plots"
    plots_dir.mkdir(parents=True, exist_ok=True)

    PlotGeometry.plotGeometry(contour, channel)
    plt.savefig(plots_dir / "1_Geometry.png", dpi=300, bbox_inches="tight")

    HotGasFlow.plotHotGasFlow(contour, hot_gas)
    plt.savefig(plots_dir / "2_HotGasFlow.png", dpi=300, bbox_inches="tight")

    ChannelPerformance.plotChannelPerformance(contour, hot_gas, coolant_flow)
    plt.savefig(plots_dir / "3_ChannelPerformance.png", dpi=300, bbox_inches="tight")

    Structural.plotStructuralSizing(contour, struct_results)
    plt.savefig(plots_dir / "4_StructuralSizing.png", dpi=300, bbox_inches="tight")

    ManifoldPerformance.plotManifoldResults(contour, manifold_opt, cad_loft)
    plt.savefig(plots_dir / "5_ManifoldPerformance.png", dpi=300, bbox_inches="tight")

    print(f"[Outputs] Saved all 5 plots to {plots_dir}")
    plt.show()


if __name__ == "__main__":
    main()