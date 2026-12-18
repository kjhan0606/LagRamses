"""Run the actual router submission block against a fake Slurm client."""
import os
from pathlib import Path
import re
import shlex
import subprocess
from tempfile import TemporaryDirectory


def exercise(router, tools, root, fail=0, bad=0):
    root.mkdir()
    binary = root/'bin'
    binary.mkdir()
    fake = binary/'sbatch'
    fake.write_text('''#!/bin/bash
set -eu
n=$(cat "$FAKE_COUNTER")
n=$((n+1))
printf '%s\\n' "$n" > "$FAKE_COUNTER"
printf '%s|%s\\n' "$n" "$*" >> "$FAKE_CALLS"
if [[ "$n" == "$FAKE_FAIL_AT" ]]; then exit 2; fi
if [[ "$n" == "$FAKE_BAD_AT" ]]; then echo bad-id; exit 0; fi
echo $((700000+n))
''')
    fake.chmod(0o755)
    (root/'counter').write_text('0\n')
    text = router.read_text()
    start = text.index('submit() {\n')
    end = text.index('\nsha256sum job.sbatch',start)
    block = text[start:end]
    prefix = '\n'.join(('set -Eeuo pipefail', f'root={shlex.quote(str(root))}',
                        f'scripts={shlex.quote(str(tools))}', 'rev=abc123', 'parentid=1779513'))
    env = dict(os.environ, PATH=str(binary)+':'+os.environ['PATH'],
               FAKE_COUNTER=str(root/'counter'), FAKE_CALLS=str(root/'calls'),
               FAKE_FAIL_AT=str(fail), FAKE_BAD_AT=str(bad))
    run = subprocess.run(['bash','-c',prefix+'\n'+block],env=env,text=True,capture_output=True)
    calls = (root/'calls').read_text().splitlines()
    receipts = (root/'submitted.tsv').read_text().splitlines()
    return run, calls, receipts


def main():
    tools = Path('provenance/tools').resolve()
    router = tools/'dwarf_catalog_recovery_router.sbatch'
    names = ['catalog','trace','links','pair','regions','aperture','screen']
    files = ['dwarf_catalog','dwarf_trace_all','dwarf_overlap','dwarf_pair_check',
             'dwarf_zoom_regions','dwarf_aperture','dwarf_zoom_screen']
    for name in files:
        text = (tools/(name+'.sbatch')).read_text()
        assert not re.search(r'(?m)^#SBATCH\s+(?:--nodes(?:[= ]|$)|-N|--exclusive)',text)
    with TemporaryDirectory(prefix='rar-dwarf-router-') as directory:
        root = Path(directory)
        run,calls,receipts = exercise(router,tools,root/'ok')
        assert run.returncode == 0, run.stderr
        assert receipts == [f'{n}\t{700001+i}' for i,n in enumerate(names)]
        assert len(calls) == 7
        for name,line in zip(files,calls,strict=True):
            assert str(tools/(name+'.sbatch')) in line
            assert '--exclusive' not in line and '--nodes' not in line
        for index,dep in {1:'700001',2:'700001',3:'700002:700003',4:'700002',
                          5:'700002',6:'700004:700005:700006'}.items():
            assert '--dependency=afterok:'+dep in calls[index]
        assert calls[0].endswith(' abc123 512 1779513')
        assert calls[-1].endswith(' abc123 512 700001 700002 700004 700005 700006')
        for mode in ('failure','invalid'):
            run,calls,receipts = exercise(router,tools,root/mode,fail=4 if mode=='failure' else 0,
                                          bad=4 if mode=='invalid' else 0)
            assert run.returncode != 0 and len(calls) == 4
            assert receipts == [f'{n}\t{700001+i}' for i,n in enumerate(names[:3])]
    print('DWARF_RECOVERY_GRAPH_TEST_PASSED')


if __name__ == '__main__':
    main()
