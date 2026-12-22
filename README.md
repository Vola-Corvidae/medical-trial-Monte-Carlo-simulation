# Medical trial Monte Carlo simulation
The primary purpose of this project is documentation, only a minimum level of comfort is provided. It is used to estimate the probability of success (PoS) of a specific clinical trial (the SELLAS Life Sciences REGAL phase 3 trial) using Monte Carlo simulations. For the background, see my blog post on [Monte Carlo simulations for the REGAL clinical trial](https://vola-corvidae.com/artikel/monte_carlo_simulations_sls.html). Note that the assumptions have changed since that post.

# Installation and usage
Requirements: a C++20 compiler, the Boost headers, and Python 3 with pandas, numpy and matplotlib.

1. Adapt the Boost path in `build_windows.bat` or `build_linux.sh`.
2. Build: run `build_windows.bat` in the "x64 Native Tools Command Prompt for VS", or `sh build_linux.sh` on Linux.
3. Run: `SLSMonteCarlo.exe config.txt` on Windows, or `./SLSMonteCarlo config.txt` on Linux. Depending on your machine, this takes around 15 minutes.
4. Visualize: `python analyze_simulation.py` in the same folder. `analyze_simulation.py` uses pandas, numpy und matplotlib.

The PoS is printed on the command line. Results per grid cell are written to `simulation_results.csv`, individual accepted trials to `simulation_Os_Hr.csv`.

# Parameters
See the comments in `config.txt`. The cure fraction option (`gpsCureFrac=true`) is experimental.

# Results
- `results_latest`: created during the week following 2026-10-28 (announcement of the last event). Uses priors similar to post_hoc, excluding lost to follow-up, which was not yet implemented at that point, PoS 45.8%
- `results_posthoc`: created after the trial results were published on 2026-11-17, using the current `config.txt`, PoS 42.4%

# Disclaimer
As of December 2026, the author holds SLS options that profit from a rising share price. This work was conducted independently, without compensation from or affiliation with SELLAS Life Sciences, and is intended for educational purposes only. It is not investment or medical advice, nor a recommendation to buy, hold, or sell any security. The results depend on the model's assumptions and may be wrong.
