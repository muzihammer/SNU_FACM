from utils.settings import DEBUG
import numpy as np
from decimal import Decimal
import utils.constants as C

class Reaction:
    def __init__(self, input_molecules, output_molecules, AEk, active=True, aqueous=False, photolysis=False):  #[{Molecule, num}, {Molecule, num}, ...] -> [{Molecule, num}, {Molecule, num}, ...]
        self.input_molecules = input_molecules
        self.output_molecules = output_molecules
        self.AEk = AEk
        self.k = None
        self._active = active
        self._photolysis = photolysis
        self._aqueous = aqueous

        self._solar_elevation_angle = np.pi

    def __str__(self):
        ret = "[Reaction]:\t"
        for i, (molecule, coeff) in enumerate(self.input_molecules):
            ret += str(coeff)
            ret += molecule
            if i < len(self.input_molecules) - 1:
                ret += "\t+\t"
            else:
                ret += "\t==>\t"
        for i, (molecule, coeff) in enumerate(self.output_molecules):
            ret += str(coeff)
            ret += molecule
            if i < len(self.output_molecules) - 1:
                ret += "\t+\t"
            else:
                ret += "\t"
        ret += "k: "
        ret += "{:.2e}".format(self.k)
        
        return ret

    
    
    def calculateReactionCoefficients(self, T, zenith_angle, average_depth):
        A, E, k = self.AEk
        if k == "x":
            if E == "x":
                self.k = Decimal(A)
            else:
                self.k = Decimal(A) * np.exp(Decimal(E)/T)
        elif type(k) == float:        #숫자인 경우
            self.k = Decimal(k)
        else:
            if k == "KMT03":
                FC3 = Decimal(0.35)
                K30 = Decimal(3.6E-30) * C.M * np.power(T/300, Decimal(-4.1))
                K31 = Decimal(1.9E-12) * np.power(T/300, Decimal(0.2))
                KR3 = K30/K31
                NC3 = Decimal(0.75) - Decimal(1.27) * np.log10(FC3)
                F3 = np.power(10, np.log10(FC3) / (1 + (np.log10(KR3)/NC3) ** 2))
                self.k = (K30 * K31) * F3 / (K30 + K31)
            elif k == "KMT04":
                FC4 = Decimal(0.35)
                K40 = Decimal(1.3E-3) * C.M * np.power(T/300, Decimal(-3.5)) * np.exp(-11000/T)
                K41 = Decimal(9.7E+14) * np.power(T/300, Decimal(0.1)) * np.exp(-11080/T)
                KR4 = K40/K41
                NC4 = Decimal(0.75) - Decimal(1.27) * np.log10(FC4)
                F4 = np.power(10, np.log10(FC4) / (1 + (np.log10(KR4)/NC4) ** 2))
                self.k = (K40 * K41) * F4 / (K40 + K41)
            elif k == "KMT05":
                # self.k = Decimal(1.44E-13) * (1 + (C.M/Decimal(4.2E19)))
                self.k = Decimal(1.44E-13) * (300/T)
            elif k == "KMT06":
                KMT06 = 1 + (Decimal(1.4E-21) * np.exp(2200/T) * C.ATM_H2O)
                self.k = Decimal(2.2E-13) * np.exp(600/T) * KMT06
            elif k == "KMT07":
                FC7 = Decimal(0.81)
                K70 = Decimal(7.4E-31) * C.M * np.power(T/300, Decimal(-2.4))
                K71 = Decimal(3.3E-11) * np.power(T/300, Decimal(-0.3))
                KR7 = K70/K71
                NC7 = Decimal(0.75) - Decimal(1.27) * np.log10(FC7)
                F7 = np.power(10, np.log10(FC7) / (1 + (np.log10(KR7)/NC7) ** 2))
                self.k = (K70 * K71) * F7 / (K70 + K71)
            elif k == "KMT08":
                FC8 = Decimal(0.41)
                K80 = Decimal(3.2E-30) * C.M * np.power(T/300, Decimal(-4.5))
                K81 = Decimal(3.0E-11)
                KR8 = K80/K81
                NC8 = Decimal(0.75) - Decimal(1.27) * np.log10(FC8)
                F8 = np.power(10, np.log10(FC8) / (1 + (np.log10(KR8)/NC8) ** 2))
                self.k = (K80 * K81) * F8 / (K80 + K81)
            elif k == "KMT09":
                FC9 = Decimal(0.4)
                K90 = Decimal(1.4E-31) * C.M * np.power(T/300, Decimal(-3.1))
                K91 = Decimal(4.0E-12)
                KR9 = K90/K91
                NC9 = Decimal(0.75) - Decimal(1.27) * np.log10(FC9)
                F9 = np.power(10, np.log10(FC9) / (1 + (np.log10(KR9)/NC9) ** 2))
                self.k = (K90 * K91) * F9 / (K90 + K91)
            elif k == "KMT11":
                K3 = Decimal(6.5E-34) * np.exp(1335/T)
                K4 = Decimal(2.7E-17) * np.exp(2199/T)
                K1 = Decimal(2.4E-14) * np.exp(460/T)
                K2 = (K3 * C.M) / (1 + (K3 * C.M / K4))
                self.k = K1 + K2
            elif k == "KMT12":
                FC12 = Decimal(0.53)
                K120 = Decimal(2.5E-31) * C.M * np.power(T/300, Decimal(-2.6))
                K121 = Decimal(2.0E-12)
                KR12 = K120/K121
                NC12 = Decimal(0.75) - Decimal(1.27) * np.log10(FC12)
                F12 = np.power(10, np.log10(FC12) / (1 + (np.log10(KR12)/NC12) ** 2))
                self.k = (K120 * K121 * F12) / (K120 + K121)
            elif k == "CL22":
                k0 = Decimal(1.6E-31) * C.M * np.power(T/300, Decimal(-3.4))
                kinf = Decimal(7.0E-11)
                self.k = k0 * kinf * Decimal(0.4) / (k0 + kinf)
            elif k == "CL23":
                k0 = Decimal(2.0E-32) * C.M * np.power(T/300, Decimal(-4.0))
                kinf = Decimal(1.0E-11)
                self.k = k0 * kinf * Decimal(0.45) / (k0 + kinf)
            elif k == "CL29":
                k0 = Decimal(3.7E-7) * C.M * np.exp(-7690/T)
                kinf = Decimal(1.8E14) * np.exp(-7690/T)
                self.k = k0 * kinf * Decimal(0.45) / (k0 + kinf)
            elif k == "BR6":
                self.k = Decimal(4.2E-31) * C.N2 * np.power(T/300, Decimal(-2.4))
            elif k == "BR18":
                self.k = Decimal(5.4E-31) * C.N2 * np.power(T/298, Decimal(-3.2))


        if self._photolysis:
            self.k *= max(Decimal(0), Decimal(np.cos(zenith_angle)))
            if average_depth < Decimal(0):
                self.k *= np.exp(average_depth / C.epsilon_lambda)
        if self._aqueous >= 1 and not self._photolysis:
            for i in range(self._aqueous - 1):
                self.k /= C.M_to_number_density
        


    def getPhotolysis(self):
        return self._photolysis



