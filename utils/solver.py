from decimal import Decimal
import numpy as np
import bisect
import matplotlib.pyplot as plt
import time
import pandas as pd

from utils.molecule import Molecule
from utils.reaction import Reaction
from utils.box import Box
import utils.constants as C
import utils.macro as M

class Solver:
    def __init__(self):
        self.boxes = list() #list of box
        self.gas_molecule_lsit = list()

    def readBoxDatas(self, filename):
        df = pd.read_excel(filename)
        for idx, item in df.iterrows():
            top_depth = Decimal(item["Top Depth"])
            bottom_depth = Decimal(item["Bottom Depth"])
            zone = int(item["zone"])
            self.boxes.append(Box(top_depth, bottom_depth, zone))

    def readElements(self, filename):
        df = pd.read_excel(filename)
        df = df.fillna("x")
        # print(df)
        for box in self.boxes:
            for idx, item in df.iterrows():
                if item["Gas Phase"] != "x":
                    box.addGasPhaseMolecule(Molecule(item["Gas Phase"], C.ppbv_to_number_density * Decimal(item["ppb(g)"]), Decimal(item["mass(g)"]), active=(int(item["active(g)"]) == 1)))
                    if idx == 0 and int(item["active(g)"]) == 1:
                        self.gas_molecule_lsit.append(item["Gas Phase"])
                if box.getZone() == M.FIRN:
                    if item["Liquid Phase (neutrals)"] != "x":
                        box.addLiquidPhaseMolecule(Molecule(item["Liquid Phase (neutrals)"], C.M_to_number_density * Decimal(item["M(l)"]), Decimal(item["mass(l)"]), Decimal(item["K0H"]), Decimal(item["H/R"]), active=(int(item["active(l)"]) == 1)))
                    if item["Liquid Phase (ions)"] != "x":
                        box.addLiquidPhaseIon(Molecule("i_" + item["Liquid Phase (ions)"], C.M_to_number_density * Decimal(item["M(i)"]), Decimal(item["mass(i)"]), active=(int(item["active(i)"]) == 1)))
        for box in self.boxes:
            if box.getZone() == M.FIRN:
                box.addLiquidPhaseMolecule(Molecule("H2O", C.AQU_H2O, Decimal(18.015), 0, 0, False))
        for box in self.boxes:
            box.sortMoleculeDict()


    def _equationToList(self, equation):
        equation = equation.split("+")
        result = list()
        for elem in equation:
            i = 0
            while ord(elem[i]) < 65 or 90 < ord(elem[i]):
                i += 1
            coeff = (Decimal(1) if i == 0 else Decimal(elem[0:i]))
            if elem[i:].find("PLUS") > 0 or elem[i:].find("MINUS") > 0: #이온이면
                result.append(["i_"+elem[i:], coeff])
            else:
                result.append([elem[i:], coeff])

        return result

    def printAllBoxes(self):
        for box in self.boxes:
            print(box)
    
    def readReactions(self, gas_phase_filename, aqueous_phase_filename):
        df_gas = pd.read_excel(gas_phase_filename)
        df_aqueous = pd.read_excel(aqueous_phase_filename)
        print(df_gas)
        print(df_aqueous)
        for box in self.boxes:
            for idx, item in df_gas.iterrows():
                if int(item["active"]) == 1:
                    input_molecules = self._equationToList(item["Before"])
                    output_molecules = self._equationToList(item["After"])
                    box.addGasPhaseReaction(Reaction(input_molecules, output_molecules, [item["A"], item["E"], item["k"]], active=(int(item["active"]) == 1), aqueous=0, photolysis=(int(item["photolysis"]) == 1)))
            if box.getZone() == M.FIRN:
                for idx, item in df_aqueous.iterrows():
                    if int(item["active"]) == 1:
                        input_molecules = self._equationToList(item["Before"])
                        output_molecules = self._equationToList(item["After"])
                        box.addAqueousPhaseReaction(Reaction(input_molecules, output_molecules, [item["A"], item["E"], item["k"]], active=(int(item["active"]) == 1), aqueous=int(item["n"]), photolysis=(int(item["photolysis"]) == 1)))

    def initTemperature(self):
        t = 0
        boundary_temperature = C.T + C.Tamp * Decimal(np.sin(((2*np.pi)/(24*3600)) * (t - C.t_min)))
        for box in self.boxes:
            box.setTemperature(boundary_temperature)

    def calculateTemperatures(self, t, dt):  #현재 시간 t, 이전 시간 t - dt
        boundary_temperature = C.T + Decimal(C.Tamp * np.sin(((2*np.pi)/(24*3600)) * (t - C.t_min)))
        for box in self.boxes:
            if box.getZone() == M.ATMOSPHERE:
                box.setTemperature(boundary_temperature)
            else:
                box.setTemperature(boundary_temperature)
                break
        dT_dz = list()
        dT_dz.append(Decimal(0))
        for left in range(len(self.boxes) - 1):
            if self.boxes[left].getZone() == M.FIRN:
                dT_dz.append((self.boxes[left].getTemperature() - self.boxes[left+1].getTemperature()) / (self.boxes[left].getAverageDepth() - self.boxes[left+1].getAverageDepth()))
        dT_dz.append(Decimal(0))
        d2T_dz2 = list()

        for left in range(len(dT_dz) - 1):
            d2T_dz2.append(dT_dz[left] - dT_dz[left+1])

        box_it = 0
        for left in range(len(self.boxes)):
            if self.boxes[left].getZone() == M.FIRN:
                present_temperature = self.boxes[left].getTemperature()
                self.boxes[left].setTemperature(present_temperature + dt * (C.k_eff/(C.rho * C.C_rho)) * d2T_dz2[box_it] / (self.boxes[left - 1].getAverageDepth() - self.boxes[left].getAverageDepth()))
                box_it += 1





    def calculateZenithAngle(self, t):
        t_to_angle = (np.pi / (12 * 3600)) * float(t) - np.pi
        solar_zenith_angle = np.arccos(np.sin(C.delta) * np.sin(C.phi) + np.cos(C.delta) * np.cos(C.phi) * np.cos(t_to_angle))
        return solar_zenith_angle
    
    def calculateDiffusionCoefficients(self):       #molecule마다 다름
        for box in self.boxes:
            if box.getZone() == M.FIRN:
                box.calculateDiffusionCoefficients()

    def calculateReactionCoefficients(self, t):        #reaction마다 다름
        zenith_angle = self.calculateZenithAngle(t)
        for box in self.boxes:
            box.calculateReactionCoefficients(t, zenith_angle)
        
    def initAqueousNumberDensity(self):
        for box in self.boxes:
            if box.getZone() == M.FIRN:
                box.initAqueousNumberDensity()
    

    def saveInitData(self):
        for box in self.boxes:
            box.saveData(-60)

    def saveData(self, t):
        for box in self.boxes:
            box.saveData(t)

    def runReactions(self, t, dt):
        print("t: ", t, "\tdt: ", dt)
        for box in self.boxes:
            box.react()
        for box in self.boxes:
            box.update(dt)

    def applyDiffusion(self, dt):
        for molecule in self.gas_molecule_lsit:
            dC_dz = list()
            dC_dz.append(Decimal(0))
            for left in range(len(self.boxes) - 1):
                if self.boxes[left].getZone() == M.FIRN:
                    dC_dz.append((self.boxes[left].gas_phase_molecules[molecule].getNumberDensity() - self.boxes[left+1].gas_phase_molecules[molecule].getNumberDensity()) / (self.boxes[left].getAverageDepth() - self.boxes[left+1].getAverageDepth()))
            dC_dz.append(Decimal(0))
            d2C_dz2 = list()

            for left in range(len(dC_dz) - 1):
                d2C_dz2.append(dC_dz[left] - dC_dz[left+1])
            
            box_it = 0
            for left in range(len(self.boxes)):
                if self.boxes[left].getZone() == M.FIRN:
                    self.boxes[left].gas_phase_molecules[molecule].updateDiffusion(dt * d2C_dz2[box_it] / (self.boxes[left - 1].getAverageDepth() - self.boxes[left].getAverageDepth()))
                    box_it += 1

    def applyHenrysLaw(self):
        for box in self.boxes:
            box.applyHenrysLaw()

        
    def plotResult(self, box_id):
        box = self.boxes[box_id]
        box.plotResult()

    def plotImportantResults(self):
        cut = 400

        
        legend = list()
        for box in self.boxes:
            if box.getAverageDepth() > Decimal(-0.04) and box.getAverageDepth() < Decimal(-0.02):
                continue
            plt.plot(np.array(box.result_else["time"][cut:])/3600, box.result_else["JHONO"][cut:])
            plt.ylabel("J_HONO[s-1]")
            plt.xlabel("time[h]")
            legend.append("{:.2f}".format(box.getAverageDepth()) + "[m]")
        plt.legend(legend)
        plt.show()

        #OH conc.
        legend = list()
        ylabel = "[ppbv]"
        for box in self.boxes:
            if box.getAverageDepth() > Decimal(-0.04) and box.getAverageDepth() < Decimal(-0.02):
                continue
            plt.plot(np.array(box.result_else["time"][cut:])/3600, np.array(box.result_gas["NO"][cut:])*1000)
            plt.ylabel("NO[pptv]")
            plt.xlabel("time[h]")
            legend.append("{:.2f}".format(box.getAverageDepth()) + "[m]")
        plt.legend(legend)
        plt.show()


        #CL conc.
        legend = list()
        for box in self.boxes:
            if box.getAverageDepth() > Decimal(-0.04) and box.getAverageDepth() < Decimal(-0.02):
                continue
            plt.plot(np.array(box.result_else["time"][cut:])/3600, box.result_gas["CL"][cut:])
            plt.ylabel("CL"+ylabel)
            plt.xlabel("time[h]")
            legend.append("{:.2f}".format(box.getAverageDepth()) + "[m]")
        plt.legend(legend)
        plt.show()

        #CH4 conc.
        legend = list()
        for box in self.boxes:
            if box.getAverageDepth() > Decimal(-0.04) and box.getAverageDepth() < Decimal(-0.02):
                continue
            plt.plot(np.array(box.result_else["time"][cut:])/3600, box.result_gas["CH4"][cut:])
            plt.ylabel("CH4"+ylabel)
            plt.xlabel("time[h]")
            legend.append("{:.2f}".format(box.getAverageDepth()) + "[m]")
        plt.legend(legend)
        plt.show()

        ylabel = "[#cm-3]"
        
        #OH conc. d<0.2
        legend = list()
        for box in self.boxes:
            if box.getAverageDepth() > Decimal(-0.04) and box.getAverageDepth() < Decimal(-0.02):
                continue
            if box.getAverageDepth() > Decimal(-0.25):
                plt.plot(np.array(box.result_else["time"][cut:])/3600, np.array(box.result_gas["OH"][cut:])*C.ppbv_to_number_density)
                plt.ylabel("OH"+ylabel)
                plt.xlabel("time[h]")
                legend.append("{:.2f}".format(box.getAverageDepth()) + "[m]")
        plt.legend(legend)
        plt.show()


        legend = list()
        for box in self.boxes:
            if box.getAverageDepth() > Decimal(-0.04) and box.getAverageDepth() < Decimal(-0.02):
                continue
            if box.getAverageDepth() > Decimal(-0.25):
                plt.plot(np.array(box.result_else["time"][cut:])/3600, np.array(box.result_gas["O3"][cut:]))
                plt.ylabel("O3[ppbv]")
                plt.xlabel("time[h]")
                legend.append("{:.2f}".format(box.getAverageDepth()) + "[m]")
        plt.legend(legend)

        plt.show()
        legend = list()
        c = "purple"
        for box in self.boxes:
            if box.getAverageDepth() > Decimal(-0.04) and box.getAverageDepth() < Decimal(-0.02):
                continue
            if box.getAverageDepth() < Decimal(-0.25):
                plt.plot(np.array(box.result_else["time"][cut:])/3600, np.array(box.result_gas["CH4"][cut:]), c=c)
                c = "brown"
                plt.ylabel("CH4[ppbv]")
                plt.xlabel("time[h]")
                legend.append("{:.2f}".format(box.getAverageDepth()) + "[m]")
        plt.legend(legend)
        plt.show()

        legend = list()
        for box in self.boxes:
            if box.getAverageDepth() > Decimal(-0.04) and box.getAverageDepth() < Decimal(-0.02):
                continue
            plt.plot(np.array(box.result_else["time"])/3600, box.result_else["temperature"])
            plt.ylabel("Temperature[K]")
            plt.xlabel("time[h]")
            legend.append("{:.2f}".format(box.getAverageDepth()) + "[m]")
        plt.legend(legend)
        plt.show()
        


    def plotOneResult(self, result, symbol):
        for i, molecule in enumerate(self._molecules):
            if molecule.getSymbol() == symbol:
                plt.plot(result["time"], result[molecule.getSymbol()], c='b')
                plt.ylabel("[ppbv]")
                plt.legend((molecule.getSymbol(), ))
                break
        plt.show()
        


        