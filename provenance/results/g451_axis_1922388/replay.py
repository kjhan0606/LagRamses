"""Run from a directory containing provenance/tools Python files at either recorded revision."""
import json
from pathlib import Path
from unittest.mock import patch
import numpy as np
from test_g451_joint_rar import fixture
from g451_joint_rar import compare_stellar_spin, joint_intervals
import g451_joint_resume as resume
from zoom_stellar_groups import stellar_kinematics


def evaluate(ratio):
    masses = np.array([1., ratio])
    pos = np.array([[-.1, 0., 0.], [.1, 0., 0.]])
    pos -= np.average(pos, axis=0, weights=masses)
    velocity = np.array([[0., -5., 0.], [0., 5., 0.]])
    motion = stellar_kinematics(pos, velocity, masses)
    resolution, sky, counts = fixture()
    joint = joint_intervals(resolution, sky, counts)
    joint.update(epoch="z3", aexp=.25)
    profiles = resolution["profiles"]
    for prof in profiles.values():
        for row in prof["models"].values():
            row["group"] = dict(first_star_id=1, stars=2, stellar_mass_msun=float(masses.sum()),
                                kinematics=motion)
    joint["stellar_spin"] = compare_stellar_spin({k: dict(l=None, q=None) for k in profiles}, profiles)
    observed = dict(status="ready", stage=resume.STAGE, epoch="z3", pair_job="301",
                    projected_job="401", writers=dict(l13=dict(l="103", q="104")))
    with patch.object(resume, "receipt", return_value=({}, lambda key: "303")):
        request = resume.continuation_request(Path("."), observed, joint, "501")
    return dict(mass_ratio=ratio, kappa_co=motion["kappa_co"], spin_axis=motion["spin_axis"],
                omissions=motion["leave_one_out_spin"], support=joint["status"],
                clean_count=joint["projected_intervals_without_enclosed_coarse_cdm"],
                dependent_frames=joint["stellar_spin"].get("single_star_dependent_frames"),
                decision={k: request[k] for k in ("status", "epoch", "target", "reason") if k in request})


print(json.dumps([evaluate(ratio) for ratio in (1., 1.e-6)], indent=2, allow_nan=False))
