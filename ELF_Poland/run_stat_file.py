import numpy as np
from ELA11C_ADCread import *

filename = 'bukkos_teto/20261202/202612021400.dat'
# Load raw bytes and run your existing reader
with open(filename, "rb") as f:
    raw = np.frombuffer(f.read(), dtype=np.uint8)

Bx, By, nr, tini = ela11c_adc_read(filename)

print("Header bytes 0..63:", raw[:64].tolist())
print("header in ascii: ", str(raw[:64]))
print("tini:", tini, " 1000*tini:", 1000*tini, " total samples:", nr)

print("Last 50 raw Bx: \n", Bx[-50:])
print("Last 50 raw By: \n", Bx[-50:])
print("Last 1000 raw bytes:", raw[-1000:].tolist())
