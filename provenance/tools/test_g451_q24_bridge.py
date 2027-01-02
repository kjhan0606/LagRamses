"""Exercise G451 checkpoint selection without opening production outputs."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import g451_q24_bridge as bridge
import g451_rank_epoch as epoch


class Bridge(unittest.TestCase):
    def test_numbering(self):
        self.assertEqual(epoch.interval('q',7,'q24step1055'), (None,24,64))
        for model,number in [('l',7),('q',6),('q',8)]:
            with self.assertRaises(AssertionError):
                epoch.interval(model,number,'q24step1055')
        for model,number in [('l',7),('q',7),('q',8)]:
            self.assertEqual(epoch.interval(model,number,'same24')[:2], (24,19))
        self.assertEqual(epoch.saved_step_limit({'route':'q24step1055'},'q'),512)

    def test_origin(self):
        policy=dict(model='q',route='q24step1055',start_step=1055,preserve_hilbert=True,
                    input_number=7,output_number=8,source_record=dict(writer=64,step=1055),
                    bridge_writer=1927798,hydro_transport='llf_sonic_minmod')
        with self.assertRaises(AssertionError):
            epoch.check_q24_bridge(Path('.'),policy)

    def test_cutoff(self):
        with TemporaryDirectory() as root:
            path=Path(root)/'log'
            prefix=' Job control: extra output requested at step   1055\n Fine step=   1056 t=-30\n'
            path.write_text(prefix+'RAR_GLOBAL_INVENTORY_V1truncated')
            self.assertEqual(bridge.replay_prefix(path),prefix)
            for bad in [prefix[:-1],prefix+prefix,prefix.replace('1055','1054')]:
                path.write_text(bad)
                with self.assertRaises((ValueError,AssertionError)):
                    bridge.replay_prefix(path)

    def test_deck(self):
        source=' nrestart=6\n nstepmax=1471\n hydro=.true.\n aout=0.040000000000000001\n'
        policy=dict(start_step=959,route='same29',model='q',scheduled_aout=.04,noutput=1,
                    expected_backups=0,fbackup=10**9,periodic_steps=10**9,tout=1.e100,
                    hydro_transport='llf_sonic_minmod')
        with TemporaryDirectory() as root, patch.object(bridge,'ORIGIN',Path(root)), \
                patch.object(bridge,'read',return_value=policy), patch.object(epoch,'digest',
                return_value='c0d1afb876e99e72681bef7e4d1bc3789c982b5cd31cebb877e7edbe95ac6e48'):
            (Path(root)/'effective.nml').write_text(source)
            self.assertEqual(bridge.deck(source),source.replace('=6','=7').replace('1471','1567'))
            with self.assertRaises(AssertionError):
                bridge.deck(source.replace('true','false'))
            policy['fbackup']=50
            with self.assertRaises(AssertionError):
                bridge.deck(source)
