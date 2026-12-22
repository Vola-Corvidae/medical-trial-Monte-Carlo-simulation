@set BOOST=C:\boost\boost_1_79_0
cl /std:c++20 /O2 /EHsc /I"%BOOST%" /Fe:SLSMonteCarlo.exe SLSMonteCarlo.cpp
