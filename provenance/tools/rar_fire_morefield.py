"""Extend the pilot gravity calculation with the same grids and force filter."""
import sys
sys.path.insert(0, ".")
import native

native.check()
native.results = []
for halo in ("m11h", "m11d", "m11b"):
    for n, length in ((128, 64.), (256, 64.), (384, 96.), (512, 64.)):
        native.analyze(halo, n, length, .25)
    native.analyze(halo, 256, 64., 0.)
native.write("rings", native.results)
print("FIRE_MORE_FIELD_VERIFIED")
