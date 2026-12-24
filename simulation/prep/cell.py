import sys

xyz = [(float(line[30:38]), float(line[38:46]), float(line[46:54]))
       for line in open(sys.argv[1]) if line.startswith(("ATOM", "HETATM"))]
axes = list(zip(*xyz))
a, b, c = (round(max(v) - min(v)) for v in axes)
x, y, z = (sum(v) / len(v) for v in axes)

print(f"cellBasisVector1        {a} 0 0")
print(f"cellBasisVector2        0 {b} 0")
print(f"cellBasisVector3        0 0 {c}")
print(f"cellOrigin              {x:.2f} {y:.2f} {z:.2f}")
