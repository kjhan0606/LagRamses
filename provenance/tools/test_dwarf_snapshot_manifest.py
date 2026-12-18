"""Exercise exact manifest paths before a parent catalogue is launched."""
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory

from dwarf_snapshot_manifest import verify


def must_fail(parent, snap):
    try:
        verify(parent, snap)
    except (ValueError, FileNotFoundError):
        return
    raise AssertionError('Invalid snapshot manifest was accepted')


def main():
    with TemporaryDirectory(prefix='rar-manifest-test-') as temporary:
        parent = Path(temporary)/'parent'
        output = parent/'output_00004'
        output.mkdir(parents=True)
        data = output/'data_00004.h5'
        data.write_bytes(b'small-fixture')
        (output/'COMPLETE').write_text('complete\n')
        digest = hashlib.sha256(data.read_bytes()).hexdigest()
        manifest = parent/'artifacts.sha256'
        relative = 'output_00004/data_00004.h5'
        manifest.write_text(f'{digest}  {relative}\n')
        assert verify(parent,data)['relative_path'] == relative
        manifest.write_text(f'{digest}  {data}\n')
        assert verify(parent,data)['sha256'] == digest
        manifest.write_text(f'{digest}  {relative}.extra\n')
        must_fail(parent,data)
        manifest.write_text(f'{digest}  {relative}\n{digest}  {data}\n')
        must_fail(parent,data)
        manifest.write_text(f'{digest}  {relative}\n')
        (output/'COMPLETE').unlink()
        must_fail(parent,data)
        (output/'COMPLETE').write_text('complete\n')
        outside = Path(temporary)/'data_00004.h5'
        outside.write_bytes(b'small-fixture')
        must_fail(parent,outside)
        (parent/'output_00005').symlink_to(output, target_is_directory=True)
        must_fail(parent,parent/'output_00005/data_00004.h5')
    root = Path('/gpfs/kjhan/RAR_QUMOND/runs/qumond_split_old_work_target_1778870')
    real = root/'output_00003/data_00003.h5'
    record = verify(root,real)
    assert record['sha256'] == 'ee2c0d4c9211c63d249bac57c1c8cc0ef465decc8ca0d30ca5bd550654408a6e'
    print('DWARF_SNAPSHOT_MANIFEST_TEST_PASSED')


if __name__ == '__main__':
    main()
