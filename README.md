# Enzyme Kinetics Modeling and Analysis Using R
## A Michaelis–Menten Approach with Simulated Data

**SIMULATED DATA.** This project uses 42 synthetic initial velocities to study substrate saturation and estimate two known simulation inputs. It uses no enzyme samples or laboratory measurements.

Start with the [Persian learning guide](LEARNING_GUIDE.md) for a step-by-step explanation. The academic report is available as [HTML](report.html) and [PDF](report.pdf).

## macOS setup

1. Download and install **R** from [CRAN for macOS](https://cran.r-project.org/bin/macosx/). Under **About This Mac**, an Apple chip means you need the Apple Silicon (arm64) installer. An Intel processor requires the Intel installer.
2. Download and install **Quarto** from the [official download page](https://quarto.org/docs/download/).
3. Open **Terminal** and install the R packages once. `ggplot2` draws the figure, `svglite` exports the SVG, and `rmarkdown` installs the knitr tools that Quarto uses to run R. The PDF uses Quarto’s Typst engine.

   ```sh
   Rscript --vanilla -e 'install.packages(c("ggplot2", "svglite", "rmarkdown"), repos = "https://cloud.r-project.org")'
   Rscript --vanilla -e 'capabilities("cairo")'
   quarto check knitr
   ```

   The Cairo check should show `TRUE`. Cairo records the 300 dpi setting in the PNG file. If the check reports `FALSE`, consult the [R macOS installation notes](https://cran.r-project.org/doc/manuals/r-release/R-admin.html#Installing-R-under-macOS). Some R builds use [XQuartz](https://www.xquartz.org/) for Cairo support.

   If the default R library is unavailable for writing, start R by typing `R` in Terminal and run the `install.packages(...)` expression at the R prompt. Accept the prompt to create a personal library. Type `q()` to exit R. If Terminal cannot find an installed command, reopen Terminal and check `Rscript --version` and `quarto --version`.

## Run the analysis and render both reports

In Terminal, type `cd ` (including the trailing space), then drag the **enzyme-kinetics-r** folder into Terminal and press Return. Use `pwd` to check that you are in that folder, then run:

```sh
Rscript --vanilla analysis.R
quarto render report.qmd --to all
```

The first command runs from a clean R session. The second runs the same script through `report.qmd` and creates both reports. Regeneration writes the project’s data, figures, and results at the paths below. Keep personal edits in a separate copy of the project when experimenting.

## Files

| Path | Purpose |
| --- | --- |
| `README.md` | Project overview and macOS instructions. |
| `analysis.R` | Generates simulated data, checks it, fits the model, and writes the figures and numerical results. |
| `report.qmd` | Quarto source for the English academic report. It sources `analysis.R` and inserts values from it. |
| `report.html` | Self-contained HTML report for reading in a browser. |
| `report.pdf` | PDF report rendered with Typst. |
| `LEARNING_GUIDE.md` | Persian explanation for beginners, interview practice, exercises, and answers. |
| `data/simulated_enzyme_kinetics.csv` | One line per simulated observation, including its theoretical velocity and added noise. |
| `figures/michaelis_menten.png` | Scientific figure at 300 dpi (2,100 × 1,290 pixels). |
| `figures/michaelis_menten.svg` | Vector version of the same figure. |
| `results/parameter_estimates.csv` | Simulation inputs, estimates, units, 95% profile intervals, and absolute percentage errors. |
| `results/model_summary.txt` | Data checks, descriptive statistics, convergence, residual summaries, RMSE, and `sessionInfo()`. |
| `.gitignore` | Keeps local R, Quarto, and macOS housekeeping files out of version control. |

## Reading the results

The fitted model uses all individual observations. The starting guesses come from the simulated observations. The known inputs are used to generate the data and to score recovery. RMSE is in µmol/min and is calculated on the fitted dataset. The percentage error is `100 × abs(estimate − input) / input`. Any negative velocity produced by the noise is counted, listed in the summary, and retained at its original value.

See the report for the numerical findings, interpretation, analytical limitations, and references. The end of the model summary records the R version and graphics packages used.

## Verified installation and reproduction

On this Apple Silicon Mac, R 4.6.1 was installed through Homebrew and Quarto 1.10.19 was installed for the user account. Both `Rscript` and `quarto` are on the terminal PATH. The analysis produced identical data, parameter estimates, and figure files in separate clean R sessions. Quarto used knitr 1.52 and rendered a two-page PDF and a self-contained HTML report. See `results/model_summary.txt` for the full R session record.
