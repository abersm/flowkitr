# flowkitr

An R implementation of the Python package [FlowKit](https://github.com/whitews/flowkit) (v1.3.2) for flow cytometry analysis. It does not use flowCore, flowWorkspace or CytoML: FCS reading/writing, the Logicle/Hyperlog math, the gating engine, Gating-ML 2.0 and FlowJo workspace support are all implemented here (C for the numerical kernels, `xml2` for XML, `R6` for the object model, `ggplot2` for plots).

Note that this package was written using Claude Opus 5.5.

## Install

```r
install.packages("flowkitr_0.1.0.tar.gz", repos = NULL, type = "source")
```

Needs a C compiler. Imports: `R6`, `xml2`. Optional: `ggplot2` (plots), `jsonlite` (JSON hierarchy), `arrow` (feather archives), `testthat`.

## Quick start

```r
library(flowkitr)

# Gating-ML 2.0 + FCS files
sess <- Session$new("gml_all_gates.xml", "data1.fcs")
sess$analyze_samples()
sess$get_analysis_report()
sess$plot_gate("B07", "Polygon1")

# FlowJo 10 workspace
wsp <- Workspace$new("8_color_ICS.wsp", fcs_samples = "fcs_files/")
wsp$analyze_samples(group_name = "DEN")
wsp$get_gate_events("101_DEN084Y5_15_E01_008_clean.fcs", gate_name = "CD3+")

# Building a gating strategy in code
s <- Sample$new("data1.fcs")
gs <- GatingStrategy$new()
gs$add_transform("logicle", LogicleTransform$new(param_t = 1024, param_w = 0.5, param_m = 4.5, param_a = 0))
dims <- list(Dimension$new("FL1-H", transformation_ref = "logicle"), Dimension$new("FL2-H", transformation_ref = "logicle"))
gs$add_gate(PolygonGate$new("poly", dims, rbind(c(0.2, 0.2), c(0.8, 0.2), c(0.8, 0.8))), gate_path = "root")
res <- gs$gate_sample(s)
res$get_gate_count("poly")
export_gatingml(gs, "my_strategy.xml")
```

## Python to R

| FlowKit (Python) | flowkitr (R) |
|---|---|
| `fk.Sample(path)` | `Sample$new(path)` |
| `sample.get_events(source='raw')` | `sample$get_events(source = "raw")` |
| `fk.transforms.LogicleTransform(...)` | `LogicleTransform$new(...)` |
| `fk.gates.PolygonGate(...)` | `PolygonGate$new(...)` |
| gate path tuple `('root', 'A')` | character vector `c("root", "A")` (or `"/root/A"`) |
| gate ID tuple `(name, path)` | `list(gate_name = , gate_path = )` |
| `None` | `NULL` (quadrant range bounds use `NA`) |
| `copy.deepcopy(obj)` | `obj$clone(deep = TRUE)` |
| `obj1 == obj2` | `fk_equal(obj1, obj2)` |
| `fk.exceptions.GateReferenceError` | condition class `"GateReferenceError"` (`tryCatch(..., GateReferenceError = ...)`) |
| pandas DataFrame | `data.frame` (report `gate_path` is a list column) |
| NumPy boolean array | logical vector |
| Bokeh figure | ggplot object |
| `flowio.FlowData` / `flowio.create_fcs` | `FlowData$new()` / `create_fcs()` |

All public FlowKit classes and functions are available: `Sample`, `Matrix`, `SpectralMatrix`, the 8 transforms, `Dimension`, `RatioDimension`, `QuadrantDivider`, the 5 gate types plus `Quadrant`, `GatingStrategy`, `GatingResults`, `Session`, `Workspace`, `parse_gating_xml()`, `export_gatingml()`, `parse_wsp()`, `export_flowjo_wsp()`, `extract_wsp_sample_data()`, `extract_fcs_metadata()`, `load_samples()`, `read_multi_dataset_fcs()` and `generate_transforms()`.

## Differences from FlowKit

* **Indices are 1-based** (channel indices, `fluoro_indices`, `subsample_indices`, `time_index`).
* **Subsampling** uses R's random number generator, so subsampled events differ from Python for the same seed. The global RNG state is left untouched.
* **Plots** are static ggplot2 objects rather than interactive Bokeh figures. `plot_scatter_matrix()` returns a grid object that draws when printed.
* **FlowJo export** also writes the compensation matrix on each sample, so exported workspaces re-import correctly (FlowKit 1.3.2's exports fail this round trip). Log and arcsinh transforms can also be exported.
* `Sample$export(exclude_normal = TRUE)` keeps only flagged/negative-scatter events, as documented (FlowKit's implementation is a no-op).
* FCS keyword values keep `$` characters (FlowIO removes them from values as well as keywords), and doubled backslash delimiters are unescaped per the FCS standard.
* `Workspace$archive_results()` writes feather files when `arrow` is installed, otherwise `.rds` (or `.csv` with `format = "csv"`).
* `Session$analyze_samples(use_mp = TRUE)` uses forked processes (`parallel::mclapply`) on macOS/Linux and runs serially on Windows.

## Validation

* All 49 Gating-ML 2.0 compliance gates (`gml_all_gates.xml`) and every individual compliance file match the official truth files event for event.
* Logicle, Hyperlog, arcsinh, FlowJo log and FlowJo biex transforms are bit-identical to FlowKit; the biex LUT matches a FlowJo-exported table.
* Event data from every FCS file in FlowKit's test data matches FlowIO exactly (preprocessed log-scaled channels agree to ~1e-12, the difference between NumPy's SIMD `pow` and the C library's).
* Gate counts for 13 FlowJo workspaces (Boolean, ellipse, quadrant, reused-quadrant, biex and arcsinh examples, 3 x 290k-event samples) match FlowKit for every gate in every sample.
* `tests/testthat` holds 450+ expectations ported from FlowKit's test suite. Small data is bundled; set `FLOWKIT_DATA` to a FlowKit checkout's `data/` folder to also run the 8-color and spectral tests.

## License

BSD 3-Clause, like FlowKit. The Gating-ML XSD schemas in `inst/extdata` are from the ISAC Gating-ML 2.0 standard.
