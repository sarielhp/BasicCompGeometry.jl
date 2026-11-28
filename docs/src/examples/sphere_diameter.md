# Diameter on the sphere

`sphere_diameter.jl` first builds a fully expanded bounding box tree (`BBT`) of
200 random points on a circle and draws it level by level with `BBT.Tree_draw`
(one PDF page per level; this needs the `BBTCairoExt` extension, loaded by
`using Cairo, Colors`). It then compares the approximate diameter (`approx_diameter(P, 0.1)`)
with `exact_diameter` on random point sets on the sphere in 2D and 3D, for
$N = 2, 4, \dots, 2^{12}$ points in 2D and up to $2^{10}$ in 3D, and writes the values and timings as Markdown
tables. The image shows one level of the tree.

![One level of a bounding box tree of points on a circle](../figs/sphere_diameter.png)

## Running

```bash
julia --project=examples examples/sphere_diameter.jl
```

## Output

- `output/sphere_bbt.pdf`: the tree, one page per level.
- `output/results/example_2d.md`, `output/results/example_3d.md`: diameter tables.

## Files

- [`examples/sphere_diameter.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/sphere_diameter.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
