# medical trial Monte Carlo simulation
The primary purpose of this project is documentation; only a minimum level of comfort is provided. Is is used to estimate the probability of success of a specific clinical trial (namely, the Sellas Live Sciences REAGL phase 3 trial) using Monte Carlo simulations. The simulation can be performed using the program SLSMonteCarlo.cpp. The averaged point of success (PoS) is displayed on the command line, and partial results are written to the file simulation_results.csv. These partial results can be visualized using analyze_simulation.py. For more details on the background see my blog post on [Monte Carlo simulations for the REGAL clinical trial](https://vola-corvidae.com/artikel/monte_carlo_simulations_sls.html).

# Installation and usage
Copy the .cpp and .h files into your project folder. Use build_windows.bat on Windows and build_linux.sh on Linux. The code depends on the Boost library. MsgQueue.h is meant as a reusable header-only library in a separate folder. You will probably have to adapt the build scripts to your system. Adapt the parameters as described below, then compile and run. The call is 
```
./SLSMonteCarlo config.txt
```
Depending on your machine and parameter choices, runtime should be around 15 minutes. Read the main result from the command line. Use the Python script to visualize the distributions of mOS, HR, and p-values.

# Parameters
See the comments in config.txt

# Disclaimer
As of December 2026, the author holds SLS options that profit from a rising share price. This work was conducted independently, without compensation from or affiliation with SELLAS Life Sciences, and is intended for educational purposes only. It is not investment or medical advice, nor a recommendation to buy, hold, or sell any security. The results depend on the model's assumptions and may be wrong.
