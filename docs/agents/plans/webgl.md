# WebGL plan

Status: plan for the results viewer. The [grid editor](../../../python/pgweb/README.md) is built and shares its renderer approach: WebGL 2, instanced draws, drawing on demand. Frame-rate and payload figures are targets or arithmetic, not measurements.

## Principle

The browser displays cached results. It does not produce the numbers it displays. GLSL in WebGL2 has no 64-bit floats, and baseline WebAssembly SIMD has no FMA, so browser arithmetic cannot match the engine's precision tier.

The "run it yourself" slider from the notes is allowed as a small WebAssembly simulator, visibly labelled *illustrative* and kept apart from published results.

## Baseline

| Choice | Reason |
| --- | --- |
| WebGL2 | Instancing, integer and 3D textures, uniform buffers |
| No required extensions | Optional ones switch on extras only |
| Plain JavaScript modules with a thin GL wrapper | A handful of draw programs do not need a scene graph or a build step |
| WebGPU later, behind the same renderer interface | Compute shaders would help density plots |

Optional: `EXT_color_buffer_float` (float render targets), `EXT_float_blend` (32-bit float blending), `EXT_disjoint_timer_query_webgl2` (GPU timing). Query limits at startup. The guaranteed texture size in WebGL2 is only 2048 (general knowledge; check the spec), so lay out data in 2D and never as one long row.

## Views

| View | Technique |
| --- | --- |
| Network map: buses and lines | Instanced quads, state read from textures |
| Outage replay over time | Same geometry, time as a uniform |
| County outages and weather | Triangulated polygons, small raster textures |
| Joint density of two states `(X_i, X_j)` given `Y` | Pre-binned 2D histogram from the engine, drawn as a heatmap |
| Energy landscape: `H` and the saddle | Heightfield or contours from a cached grid, trajectory overlaid |
| Independent vs weather-conditioned `P(>= k)` | SVG or 2D canvas; a few hundred points need no GL |

Histograms are binned on the server side from all scenarios. Plotting a sample of points would hide the tail, which is the result that matters.

## Data layout on the GPU

**Static geometry, dynamic textures.** Upload positions once. State lives in textures indexed by entity and time. Moving the time slider changes one uniform and uploads nothing.

```
entity texel:  x = id % W,  y = id / W,  layer = time step
```

- `W` is at most 2048. Use a 2D array texture; check `MAX_ARRAY_TEXTURE_LAYERS` (guaranteed minimum 256, general knowledge) and split longer horizons into chunks.
- The vertex shader reads state with `texelFetch`, using `gl_InstanceID`.
- For smooth playback, fetch steps `t` and `t+1` and mix them. Interpolate margins and loadings only. **Never interpolate discrete states** such as up or down.

**Encoding**

| Quantity | Format | Notes |
| --- | --- | --- |
| Line loading | `R8` | 0 to 200% of rating; about 0.8% per step |
| Failure probability | `R8` or `R16UI` | Store `−log10 P`. Over 16 decades, 8 bits gives 0.06 decade per step |
| Discrete state | `R8UI` | Enumerated |
| Uncertainty (relative error) | `R8` | Drives the "not resolved" style |

Reserve one code for **"no events observed"**. Zero failures in `N` samples is an upper bound near `3/N` at 95% confidence, not probability zero, and must not look like a safe line.

**Payload** at 1 byte per line and hour, for the six-day, 144-hour replay in the notes, before compression:

| Case | Lines | Size |
| --- | --- | --- |
| ACTIVSg2000 | 3,206 | 0.46 MB |
| ACTIVSg10k | 12,706 | 1.8 MB |
| ACTIVSg70k | 88,207 | 12.7 MB |

The first two can load whole. Split the largest by time chunk and voltage level.

## Rendering techniques

- **Lines.** Expand each into a quad in the vertex shader. `gl.lineWidth` above 1 is not dependable across browsers. Anti-alias in the fragment shader.
- **Draw calls.** One instanced call per layer, *target* under 20 per frame.
- **Level of detail.** Filter by voltage level first, then aggregate into zones when zoomed out. Aggregate with the maximum, not the mean, so one stressed line stays visible.
- **Precision.** Store positions relative to a local origin and keep the origin in a uniform; 32-bit world coordinates jitter at high zoom.
- **Picking.** Render entity ids to an offscreen `R32UI` target, only when the pointer moves, and read one pixel. Use a pixel buffer and fence so the read does not stall.
- **On demand.** Draw when the camera, time or data changes. No idle loop.
- **Worker.** Decode tiles in a worker. Move rendering to `OffscreenCanvas` if the main thread becomes the bottleneck.
- **Memory.** Keep a least-recently-used cache of tiles with a byte budget; delete textures explicitly. Handle `webglcontextlost` and rebuild from the cache.

## WebAssembly simulator

- Build the same `core` libraries with the `wasm128` target. Emscripten is not installed on this PC yet.
- **Threads need cross-origin isolation**, and GitHub Pages cannot set the required headers ([open request](https://github.com/orgs/community/discussions/13309), [background](https://web.dev/articles/coop-coep)). Default to one thread inside a worker. If threads become necessary, use a host that can set headers; the service-worker workaround is a fallback.
- Keep it small: one region, DC screening only.

## Accuracy and honesty in the display

- Show the query type (conditional or marginal), sample count and standard error beside every probability.
- Say "synthetic network" on every line-level view. Do not place synthetic lines on the map as if they were real.
- Do not rely on colour alone: pair it with width or dash pattern, and use a colour-blind-safe ramp.
- Provide a table of the same values, keyboard control of the time slider, and respect for reduced-motion settings.
- If WebGL2 is missing, show static images baked with the tiles.

## Budgets

| Metric | Target |
| --- | --- |
| Time slider, ACTIVSg10k, integrated laptop GPU | 60 frames per second |
| Same, ACTIVSg70k on the RTX 3060 | 60 frames per second |
| First meaningful view | Under 2 seconds on broadband |
| Initial download | Under 3 MB compressed |
| GPU memory | Under 256 MB |

The RTX 3060 is not a representative viewer. Acceptance runs on an integrated GPU and a phone.

## Build order

1. Tile format and a decoder with round-trip tests.
2. Static map of ACTIVSg2000 with fake state, then picking.
3. Time slider and uncertainty styling with one real cached run.
4. Density and energy views.
5. WebAssembly simulator.
