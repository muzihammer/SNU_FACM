from utils.settings import DEBUG
import numpy as np
from decimal import Decimal
import utils.constants as C

class Molecule:
    def __init__(self, symbol, init_number_density=0, mass=0, K0H=0, HR=0, active=True):   #[{Element, num}, {Element, num}, ...], pptv
        self._number_density = init_number_density

        self._Gamma = 0
        self._Production = 0
        self._kappa = None

        self._K0H = K0H
        self._HR = HR

        self._symbol = symbol
        self._mass = mass
        self._active = active
        
    def __lt__(self, right):
        return self._symbol < right.getSymbol()
    
    def __eq__(self, right):
        return self._symbol == right.getSymbol()
    
    def __ne__(self, right):
        return self._symbol != right.getSymbol()
        
    def __str__(self):
        return "[Molecule] Symbol: " + self._symbol + "\t\t|Mass: " + str(self._mass) + "\t|Conc.: " + str(round(self._number_density, 8)) + str(" (#/cm3)")

    def _setInitNumberDensity(self, number_density): #수정 필요
        self._number_density = number_density

    def _updateNumberDensityForwardEuler(self, h):
        
        new_number_density = self._number_density + (self._Production - self._number_density * self._Gamma) * h
        self._number_density = new_number_density

    def _updateNumberDensityBackwardEuler(self, h):
        if self._Gamma < 0:
            print("GAMMA000000000000000000000000000000000000000000000000000")
        new_number_density = (self._number_density + h * self._Production) / (1 + h * self._Gamma)        
        self._number_density = new_number_density
        if self._number_density * C.number_density_to_ppbv > 1E30:
            print(self._symbol, "@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@")
    
    def _updateNumberDensityQSSA(self, h):

        hGamma = h * self._Gamma
        new_number_density = -1

        if hGamma < 0.01:
            new_number_density = self._number_density + h * (self._Production - self._number_density * self._Gamma)
        elif 0.01 <= hGamma and hGamma <= 10:
            new_number_density = self._number_density*np.exp(-hGamma) + self._Production*(1-np.exp(-hGamma))/self._Gamma
        elif 10 < hGamma:
            new_number_density = self._Production/self._Gamma
        
        self._number_density = new_number_density

    def update(self, h, mode):
        if self._active:
            if mode == "Forward":
                self._updateNumberDensityForwardEuler(h)

            elif mode == "Backward":
                self._updateNumberDensityBackwardEuler(h)

            elif mode == "QSSA":
                self._updateNumberDensityQSSA(h)
            
            elif mode == "MIE":
                dummy = 0
        self._Gamma = 0
        self._Production = 0

    def updateDiffusion(self, dC):
        # print("Before:", self._number_density)
        self._number_density += self._kappa * dC
        # print("After:", self._number_density)


    def calculateHenryConstant(self, T):
        KH = self._K0H * np.exp(self._HR * ((1 / T) - Decimal(1 / 298)))
        return KH
        
    def setGamma(self, Gamma):
        self._Gamma = Decimal(Gamma)

    def setProduction(self, Production):
        self._Production = Decimal(Production)

    def setDiffusionCoefficient(self, kappa):
        self._kappa = kappa

    def setNumberDensity(self, number_density):
        self._number_density = number_density

    def getNumberDensity(self):
        return self._number_density   
    
    def getGamma(self):
        return self._Gamma
    
    def getProduction(self):
        return self._Production

    def getMass(self):
        return self._mass
    
    def getSymbol(self):
        return self._symbol
    
    def getActivity(self):
        return self._active
    
    def checkNegativeNumberDensity(self):    # update 안에 넣기?
        return self._number_density < 0
        