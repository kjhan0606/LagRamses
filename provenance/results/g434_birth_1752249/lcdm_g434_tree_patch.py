"""Insert a read-only ancestry census in an isolated G434 startup build."""
from pathlib import Path
import sys

path=Path(sys.argv[1])/"patch/cuRamses/diag_eint.f90"
src=path.read_text()
needle="  if(allocated(seen))deallocate(seen)"
if src.count(needle)!=1 or "RAR_G434_TREE_V1" in src:
    raise ValueError("Unexpected inventory source")
call="""  if(pic.and.call_level==0.and.(label=='before_cooling'.or.label=='after_cooling'))call rar_tree_census(label)"""
path.write_text(src.replace(needle,needle+"\n"+call)+Path(__file__).with_name("g434_tree.inc").read_text())
