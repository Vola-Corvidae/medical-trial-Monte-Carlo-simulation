@set BOOST=C:\Users\user\source\boost_1_79_0
rem @set MSGQUEUE=C:\Users\user\source\Tools\MsgQueue
cl /std:c++20 /O2 /EHsc /I"%BOOST%" /I"%MSGQUEUE%" /Fe:SLSMonteCarlo.exe SLSMonteCarlo.cpp
