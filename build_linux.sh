#!/bin/sh
BOOST=/usr/include
g++ -std=c++20 -O2 -pthread -I"$BOOST" SLSMonteCarlo.cpp -o SLSMonteCarlo
