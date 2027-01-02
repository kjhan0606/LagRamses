"""Controller and observer lineage at the G451 z29 capacity transition."""
import hashlib
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from g451_disc_context import register
from g451_stellar_watch import audit, successor
from g451_z29_transfer import check_transfer, EXPANDED, FIRST_WATCH, OLD, ORIGINAL, WRITERS
from test_g451_stellar_watch import dispatch


class Transfer(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.root = Path(d.name)
        self.rev = 'a'*40
        self.prior = dict(pair="1923299", stage="z39", writers=dict(l="1913267", q="1910324"),
                          pair_revision=ORIGINAL, next=dict(stage="z29", pair=OLD[0], **WRITERS))
        self.row = dict(parent="1923742", controller=EXPANDED, observer=self.rev,
                        jobs=dict(zip(OLD, ["31", "32", "33", "34"])), writers=dict(WRITERS),
                        afterok={"31":list(WRITERS.values()), "32":["31"], "33":["31"], "34":["33"]})
        self.write()

    def save(self, name, marker, files):
        folder = self.root/"analysis"/name
        folder.mkdir(parents=True, exist_ok=True)
        (folder/"COMPLETE").write_text(marker)
        parts = []
        for key, data in files.items():
            b = data.encode()
            (folder/key).write_bytes(b)
            parts.append(f"{hashlib.sha256(b).hexdigest()}  {key}\n")
        (folder/"artifacts.sha256").write_text(''.join(parts))

    def write(self):
        self.save("g451_stellar_watch_1923742", "G451_STELLAR_WATCH_VERIFIED z39",
                  {"audit.json":json.dumps(self.prior), "revision.txt":FIRST_WATCH, "next.txt":"z29 1923829 1923832"})
        self.save("g451_z29_transfer_1923829", "G451_Z29_TRANSFER_VERIFIED",
                  {"transfer.json":json.dumps(self.row)})
        self.save("g451_stellar_watch_33", "G451_STELLAR_WATCH_VERIFIED z29",
                  {"request.txt":self.rev+" z29 31 1923828 1913546 1923742", "revision.txt":self.rev})

    def read(self):
        return check_transfer(self.root, {}, "1923742", "33", self.rev, pair="31")

    def test_z24_replacement(self):
        from g451_z29_transfer import BRIDGE, Z29_OBSERVER
        old = dict(pair="1924292", stage="z29", writers=WRITERS, pair_revision=EXPANDED,
                   next=dict(stage="z24", pair="1927800", l="1927798", q="1927799"))
        self.save("g451_stellar_watch_1924299", "G451_STELLAR_WATCH_VERIFIED z29",
                  {"audit.json":json.dumps(old), "revision.txt":Z29_OBSERVER, "next.txt":"z24 1927800 1927801"})
        claim = self.root/"analysis/g451_stellar_watch_pair_41"
        claim.mkdir()
        (claim/"parent.txt").write_text("1924299")
        (claim/"job.txt").write_text("42")
        runs = self.root/"runs"
        left = runs/"g451_z24_l_1927798/output_00007/data_00007.h5"
        right = runs/"g451_z24_q_43/output_00008/data_00008.h5"
        policy = dict(route="q24step1055", bridge_writer=1927799, start_step=1055, input_number=7, output_number=8)
        self.save(right.parents[1], "G451_Z24_VERIFIED q",
                  {"revision.txt":BRIDGE, "policy.json":json.dumps(policy)})
        self.save("g451_stellar_watch_42", "G451_STELLAR_WATCH_VERIFIED z24",
                  {"request.txt":self.rev+" z24 41 1927798 43 1924299", "audit.json":json.dumps(dict(pair="41"))})

        def verify(l=left, q=right):
            self.save("g451_pair_update_41", "G451_PAIR_VERIFIED z24",
                      {"revision.txt":BRIDGE, "snapshots.txt":f"z24 {l} {q}"})
            return register(self.root,"1924299","42","z24",revision=self.rev)

        self.assertTrue(verify())
        with self.assertRaises(ValueError):
            verify(l=str(left).replace("1927798","1927799"))
        with self.assertRaises(ValueError):
            verify(q=str(right).replace("00008","00007"))
        (claim/"job.txt").write_text("99")
        with self.assertRaises(ValueError):
            verify()

    def test_registered(self):
        self.assertEqual(self.read(), "31")
        self.assertTrue(register(self.root, "1923742", "33", "z29", revision=self.rev))

    def test_controller(self):
        self.row["controller"] = ORIGINAL
        self.write()
        with self.assertRaises(ValueError):
            self.read()

    def test_reject_change_to_one_writer(self):
        self.row["writers"]["q"] = "1"
        self.write()
        with self.assertRaises(ValueError):
            self.read()

    def test_dependency(self):
        self.row["afterok"]["34"] = ["31"]
        self.write()
        with self.assertRaises(ValueError):
            register(self.root, "1923742", "33", "z29", revision=self.rev)

    def test_prior(self):
        self.prior["next"]["l"] = "2"
        self.write()
        with self.assertRaises(ValueError):
            self.read()

    def test_mismatch_id(self):
        with patch.dict(os.environ, SLURM_JOB_ID="71"), self.assertRaisesRegex(ValueError, "Unverified"):
            audit(self.root, self.rev, "z29", "31", WRITERS["l"], WRITERS["q"], "1923742")

    def test_reject_old_analysis_revision(self):
        self.save("g451_pair_update_31", "G451_PAIR_VERIFIED z29", {"revision.txt":ORIGINAL})
        with patch.dict(os.environ, SLURM_JOB_ID="33"), self.assertRaisesRegex(ValueError, "paired analysis"):
            audit(self.root, self.rev, "z29", "31", WRITERS["l"], WRITERS["q"], "1923742")

    def test_mixed_version(self):
        args = dispatch("z29")
        argv = args[-1][-1]["argv"]
        argv[2] = EXPANDED
        with self.assertRaises(ValueError):
            successor(*args, pin=EXPANDED)
        argv[5] = EXPANDED
        self.assertEqual(successor(*args, pin=EXPANDED)["stage"], "z24")

    def test_changed_manifest(self):
        file = self.root/"analysis/g451_z29_transfer_1923829/transfer.json"
        file.write_bytes(file.read_bytes()+b" ")
        with self.assertRaisesRegex(ValueError, "Checksum"):
            self.read()

    def test_duplicate(self):
        self.row["jobs"][OLD[3]] = "33"
        self.write()
        with self.assertRaises(ValueError):
            self.read()
