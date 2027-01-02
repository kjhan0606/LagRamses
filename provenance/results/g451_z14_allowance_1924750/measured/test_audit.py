"""Test the post-launch check with isolated example metadata and no hydro output."""
import json
import tempfile
import shutil
import unittest
from pathlib import Path
from unittest.mock import patch

import audit


class TestAudit(unittest.TestCase):
    def test_example_pair(self):
        with tempfile.TemporaryDirectory() as tmp, patch("builtins.print"), patch.object(audit, "runs", Path(tmp)), patch.object(audit, "here", Path(tmp)/"fixture"):
            shutil.copytree(Path(__file__).resolve().parent, audit.here)
            for i, (m, parent_id, step) in enumerate([('l',1923828,1340), ('q',1913546,959)],1):
                parent = audit.runs/f'g451_z29_{m}_{parent_id}'
                child = audit.runs/f'g451_z24_{m}_{i}'
                parent.mkdir()
                child.mkdir()
                text = (audit.here/f'{m}_z29.nml').read_text()
                (parent/'effective.nml').write_text(text)
                (parent/'COMPLETE').write_text(f'G451_Z29_VERIFIED {m}')
                (parent/'summary.json').write_text(json.dumps(dict(step=step)))
                policy = json.loads((audit.here/f'{m}_policy.json').read_text())
                policy['namelist'] = str(parent/'effective.nml')
                (audit.here/f'{m}_policy.json').write_text(json.dumps(policy))
                policy.update(namelist=str(child/'effective.nml'),start_step=step,output_number=7,input_number=6,
                              nstepmax=step+512,scheduled_aout=.04,redshift=24,route='same29')
                (child/'policy.json').write_text(json.dumps(policy))
                example = (audit.here/f'{m}_same29.nml').read_text()
                start = 1607 if m=='l' else 1481
                correct = example.replace(f'nstepmax={start}',f'nstepmax={step+512}')
                (child/'effective.nml').write_text(correct)
            audit.audit(['1','2'])
            for key in ['cooling=.true.', 'fbackup=1000000000', 'nstepmax=1471', 'nsinkmax=2000']:
                self.assertIn(key, correct)
                (child/'effective.nml').write_text(correct.replace(key, key+'0'))
                with self.assertRaisesRegex(ValueError,'unexpected production change'):
                    audit.audit(['1','2'])


if __name__ == '__main__':
    unittest.main()
