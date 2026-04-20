import numpy as np
from decimal import Decimal
DEBUG = False

T = 298 #K
Pa = 1013 #hPa
Na = Decimal(6.0221408E23)

degree_to_radian = np.pi / 180
phi = 36 * degree_to_radian   #위도
delta = 0 * degree_to_radian  #적위