"""GoldFlow command line."""

import argparse
import sys
from pathlib import Path

DEMO = Path(__file__).with_name("demo.yaml")


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "results":
        from goldflow.results.__main__ import main as results_main

        return results_main(sys.argv[2:])

    from goldflow.core.config import load_config
    from goldflow.export import export, output_folder
    from goldflow.pipeline import run

    parser = argparse.ArgumentParser(description="Simulate particle transport on a reach network.")
    sub = parser.add_subparsers(required=True)
    sub.add_parser("results", help="Build the results website or pack completed reports")
    for name in ("run", "demo", "cycles"):
        command = sub.add_parser(name)
        command.set_defaults(replay=name == "cycles")
        if name != "demo":
            command.add_argument("--config", type=Path, required=True)
        else:
            command.set_defaults(config=DEMO)
        command.add_argument(
            "--output", type=Path, help="Result directory (default outputs/PROJECT)"
        )
        if name == "cycles":
            command.add_argument(
                "--cells",
                type=Path,
                help="Follow 2D paths in a paired triangle field archive (.npz)",
            )
            command.add_argument(
                "--linear-stress",
                action="store_true",
                help="With --cells, interpolate stress across wet triangles",
            )
            command.add_argument(
                "--slots", type=Path, help="With --cells, supply mapped slot footprints in GeoJSON"
            )
    args = parser.parse_args()
    try:
        if args.replay:
            from goldflow.cycles import load_experiment, replay

            experiment = load_experiment(args.config)
            dest = args.output or Path("outputs") / (experiment.base.project.name + "_cycles")
            if args.cells is None:
                if args.linear_stress or args.slots:
                    parser.error("--linear-stress and --slots require --cells")
                result = replay(experiment)
                target = result.write(output_folder(dest))
                label = "Reach means"
            else:
                import hashlib
                import json

                from goldflow.mesh_cycles import trajectories
                from goldflow.particles.slots import SlotSurvey

                survey = SlotSurvey.read(args.slots, experiment.crs) if args.slots else None
                target = output_folder(dest)
                _, planar, result = next(
                    trajectories(
                        experiment,
                        args.cells,
                        target,
                        1,
                        linear_stress=args.linear_stress,
                        slot_survey=survey,
                    )
                )
                result.write(target, planar=planar)
                label = (
                    "2D paths, continuous shear" if args.linear_stress else "2D paths, cell stress"
                )
                inputs = {
                    "cells": args.cells,
                    "experiment": args.config,
                    "base_config": experiment.config.base_config,
                    "reach_fields": experiment.config.hydraulic_file,
                    "daily": experiment.config.daily_file,
                    "host": experiment.config.host_profile,
                    "network": experiment.base.data.network.local_file,
                    "elevation": experiment.base.data.elevation.local_file,
                }
                if args.slots:
                    inputs["slots"] = args.slots
                metadata = {
                    "model": label,
                    "crs": experiment.crs,
                    "seed": experiment.base.project.random_seed,
                    "slot_patches": len(survey.properties) if survey else 0,
                    "sha256": {
                        k: hashlib.sha256(v.read_bytes()).hexdigest() for k, v in inputs.items()
                    },
                }
                (target / "source.json").write_text(json.dumps(metadata, indent=2) + "\n")
            print(f"Daily forcing | {label} | {target.resolve()}")
            print(
                result.daily()
                .groupby("block")
                .tail(1)[
                    ["block", "forcing_date", "rest_n", "persistent_n", "exited_n", "mass_error_kg"]
                ]
                .to_string(index=False)
            )
            return
        cfg = load_config(args.config)
        dest = args.output or Path("outputs") / cfg.project.name
        exp = run(cfg)
        dest = export(exp, dest)
    except (ValueError, OSError, ArithmeticError, RuntimeError) as exc:
        parser.error(str(exc))
    print(f"{cfg.project.mode.upper()} | Model output only | {dest.resolve()}")
    print(
        exp.summary[
            [
                "scenario",
                "discharge_m3_s",
                "mean_distance_m",
                "resting_kg",
                "exited_kg",
                "mass_error_kg",
            ]
        ].to_string(index=False)
    )
    if cfg.visualization.enabled:
        print((dest / "viewer.html").resolve().as_uri())


if __name__ == "__main__":
    main()
