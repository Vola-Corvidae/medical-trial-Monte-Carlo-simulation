@set BOOST=C:\Users\rmich\source\boost_1_79_0
@set MSGQUEUE=C:\Users\rmich\source\Tools\MsgQueue
cl /std:c++20 /O2 /EHsc /I"%BOOST%" /I"%MSGQUEUE%" /Fe:SLSMonteCarlo.exe SLSMonteCarlo.cpp