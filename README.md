[English](README.md) | [Polski](README.pl.md)

# Pylon Top & Bottom Point Extractor

Extracts the highest (`top`) and lowest (`bottom` / ground) 3D reference points for every pylon in a classified airborne LiDAR point cloud (`.las` / `.laz`), classifies the pylon structure type geometrically, and calculates pylon heights and horizontal deflection (lean).

## Assigned Point Classes

* **Top point (`top`):**
  * `41` (`CLASS_TOP_LATTICE`) — lattice tower
  * `40` (`CLASS_TOP_NON_LATTICE`) — single monopole or two-legged portal pylon (H-frame)
* **Bottom point (`bottom`):**
  * `42` (`CLASS_BASE_STRAIN`) — strain / angle pylon (`pylon_type == "ON"`)
  * `43` (`CLASS_BASE_SUSPENSION`) — suspension pylon (`pylon_type == "P"` or missing attribute)
  * *Note:* External pylons outside the project scope (input class `46`) receive a top point only.

## Geometric Extraction Logic

1. **Spatial matching:** Matches each point in `vectors/*.shp` (`pylon_id`) to nearby pylon cloud points (`CLASS_PYLON = 45` or `CLASS_EXTERNAL_PYLON = 46`) within `SEARCH_RADIUS` (`8.0 m`).
2. **Height & ground elevation:** Total height is computed as $h = z_{\text{top}} - z_{\text{ground}}$, where $z_{\text{top}} = \max(z_{\text{pylon}})$ and $z_{\text{ground}}$ is the minimum ground elevation (`class 2`) within `2.5 m` (fallback `6.0 m`) of the base.
3. **Structure classification & XY extraction:** Analyzes the 3D bounding-box dimensions and point density of the pylon's mid-section (`30%–60%` of total height) to apply the appropriate extraction rule:

| Structure Type | Detection Rule (30%–60% Height Slice) | Top XY (`tx, ty`) | Bottom XY (`bx, by`) |
| :--- | :--- | :--- | :--- |
| **Lattice Tower** (`41`) | $\Delta x, \Delta y > 1.4\text{ m}$, $\rho_{3\text{D}} > 2.5\text{ pts/m}^3$, aspect $< 1.8$ | 2D bounding-box center of the top cap ($z > z_{\text{top}} - 0.35\text{ m}$):<br>$\left(\frac{x_{\min}+x_{\max}}{2},\; \frac{y_{\min}+y_{\max}}{2}\right)$ | 2D bounding-box center of the lower-mid leg slice ($30\%\text{–}50\%$ height, safely above dense ground vegetation) |
| **Portal Pylon** (`40`) | Span $> 1.8\text{ m}$ with two separated leg clusters ($\Vert{}c - c_{\text{ref}}\Vert{} > 0.6\text{ m}$) and an empty center gap ($\Vert{}c - c_{\text{ref}}\Vert{} < 0.35\text{ m}$) | Midpoint between the median XY centers of both legs in the top $0.8\text{ m}$ slice | Anchored to the surveyed vector point $(x_{\text{ref}}, y_{\text{ref}})$ |
| **Monopole** (`40`) | Single narrow shaft (default fallback) | Median XY of the shaft cap ($z > z_{\text{top}} - 0.5\text{ m}$) above the crossarms | Anchored to the surveyed vector point $(x_{\text{ref}}, y_{\text{ref}})$ |

### Pylon Lean / Deflection Calculation
Because `top` and `bottom` coordinates are extracted independently from the structural geometry and base reference, horizontal pylon tilt (lean) is directly derived as:

$$\Delta_{\text{lean}} = \sqrt{(x_{\text{top}} - x_{\text{bottom}})^2 + (y_{\text{top}} - y_{\text{bottom}})^2}$$

## Input & Output

**Single line or batch mode:** You can pass either a single line folder (such as `demo_lines/line_01_raw_clean`) or a parent directory containing dozens of line folders (e.g., 50 lines).

```text
<project_or_root>/
├── <line_1>/
│   ├── point_clouds/        # Input: *.las / *.laz
│   ├── vectors/             # Input: *_pylons.shp
│   └── top_bottom_points/   # Output (created automatically):
│       ├── top_bottom_<tile>.las
│       └── pylon_heights.txt
└── <line_2>/ ...
```

## Usage

```bash
# Single line with detailed console output
python pylon_top_bottom_points/extract_top_bottom_points.py demo_lines/line_01_raw_clean --verbose

# Batch processing of multiple lines
python pylon_top_bottom_points/extract_top_bottom_points.py path/to/all_lines
```