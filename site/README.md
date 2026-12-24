# Web site

Plain HTML and CSS, no build step. Open `index.html` in a browser to preview it. The workflow
`.github/workflows/pages.yml` publishes this folder with GitHub Pages.

| File | Content |
|---|---|
| `index.html` | what the ABS methods are, interactive picture (`projection.js`), when to use them |
| `guide.html` | build, first program (same code as `cpp/examples/quickstart.cpp`), which function to call |
| `benchmarks.html` | main measurements; the numbers come from the top-level `README.md`, from `docs/` and from `benchmarks_suite/RESULTS.md` |
| `history.html` | origins, timeline, references |
| `style.css`, `fonts/` | styles; the Archivo typeface is served from here (licence in `fonts/OFL.txt`), so no visitor data goes to third parties |

When a benchmark changes, update the table here as well.
