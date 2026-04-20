import numpy as np
from decimal import Decimal
DEBUG = False

k_eff = Decimal(0.25) #W1m-1K-1
rho = 300 #kg1m-3
C_rho = 2090 #Jkg-1K-1

mu = Decimal(1.6E-5) #Pa1s1
lambda_surf = Decimal(3.0E-2) #m1
h = Decimal(1.5E-2) #m1
alpha = 1
k = Decimal(8.0E-10) #m2
u_10 = Decimal(3.0) #m1s-1
tau = Decimal(0.5)
lambda_air = Decimal(7E-8) #m1

epsilon_lambda = Decimal(0.1)

Tamp = 9 #K1
t_min = 2 * 3600 #sec1

box_area = Decimal(1E-4) #m2

R = Decimal(8.314462)
T = Decimal(273.15 - 12.5) #K
Pa = 101325 #Pa
Na = Decimal(6.0221408E23)

#분자량, kg1mol-1
M_H2O = Decimal(0.018015)
M_O2 = Decimal(0.031999)
M_N2 = Decimal(0.028)
M_M = Decimal(0.02896)


ppbv_to_number_density = Decimal(2.79E10)
number_density_to_ppbv = 1/Decimal(2.79E10)
M_to_number_density = Decimal(Na/1000)



ATM_H2O = Decimal(5E3) * ppbv_to_number_density
AQU_H2O = Decimal(55.51) * M_to_number_density

N2 = Decimal(7.8E8) * ppbv_to_number_density
O2 = Decimal(2.1E8) * ppbv_to_number_density
M = Decimal(1E9) * ppbv_to_number_density


k_B = Decimal(1.380648E-23)


degree_to_radian = np.pi / 180

phi = 72 * degree_to_radian   #위도
delta = 23.5 * degree_to_radian  #적위