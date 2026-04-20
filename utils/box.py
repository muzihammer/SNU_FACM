from decimal import Decimal
import utils.constants as C
import utils.macro as M
import matplotlib.pyplot as plt

import numpy as np

class Box:
    def __init__(self, top_depth, bottom_depth, zone_id):
        self.gas_phase_molecules = dict()
        self.liquid_phase_molecules = dict()
        self.liquid_phase_ions = dict()

        self.gas_phase_reactions = list()
        self.aqueous_phase_reactions = list()

        self.top_depth = top_depth
        self.bottom_depth = bottom_depth
        self.average_depth = (top_depth + bottom_depth) / 2
        self.height = top_depth - bottom_depth
        self.volume = C.box_area * self.height

        

        self.zone = (M.FIRN if zone_id < 0.0 else M.ATMOSPHERE)
        self.temperature_boundary = (True if zone_id > -1.5 else False)

        self.gas_volume = self.volume
        self.liquid_volume = Decimal(0)
        if self.zone == M.FIRN:
            self.gas_volume = Decimal(0.7) * self.volume        #m3
            self.liquid_volume = Decimal(9E-6) * self.volume    #m3
        self.gas_volume *= Decimal(1E6)                         #cm3
        self.liquid_volume *= Decimal(1E6)                      #cm3

        self.temperature = None
        self.zenith_angle = None

        self.result_gas = dict()
        self.result_liquid = dict()
        self.result_else = dict()
        self.result_else["time"] = list()
        self.result_else["temperature"] = list()
        self.result_else["zenith_angle"] = list()
        self.result_else["JHONO"] = list()

    def __str__(self):
        ret = ""
        ret += "<=============================================Box===============================================>\n"

        ret += "Top Depth : " + str(self.top_depth) + "\n"
        ret += "Average Depth : " + str(self.average_depth) + "\n"
        ret += "Bottom Depth : " + str(self.bottom_depth) + "\n"

        ret += "Height : " + str(self.height) + "\n"

        ret += "Temperature : " + str(self.temperature) + "\n"

        ret += "Zone : " + ("FIRN" if self.zone == M.FIRN else "ATMOSPHERE") + "\n"

        ret += "Gas Phase Molecules : " + "\n"
        for molecule in self.gas_phase_molecules:
            ret += molecule + "["+"{:.2e}".format(self.gas_phase_molecules[molecule].getNumberDensity())+"]" + ", "
        
        ret += "\n"
        if self.zone == M.FIRN:
            ret += "Aqueous Phase Molecules : " + "\n"
            for molecule in self.liquid_phase_molecules:
                ret += molecule + "["+"{:.2e}".format(self.liquid_phase_molecules[molecule].getNumberDensity())+"]" + ", "
    
            ret += "\n"

            ret += "Aqueous Phase Ions : " + "\n"
            for molecule in self.liquid_phase_ions:
                ret += molecule + "["+"{:.2e}".format(self.liquid_phase_ions[molecule].getNumberDensity())+"]" + ", "
        
        ret += "\n"
        ret += "===========Gas Phase Reactions=============\n"
        for reaction in self.gas_phase_reactions:
            ret += str(reaction) + "\n"
            
        ret += "\n"
        if self.zone == M.FIRN:
            ret += "===========Aqueous Phase Reactions=============\n"
            for reaction in self.aqueous_phase_reactions:
                ret += str(reaction) + "\n"


        return ret
        
    def addGasPhaseMolecule(self, molecule):
        self.gas_phase_molecules[molecule.getSymbol()] = molecule
        self.result_gas[molecule.getSymbol()] = list()

    def addLiquidPhaseMolecule(self, molecule):
        self.liquid_phase_molecules[molecule.getSymbol()] = molecule
        self.result_liquid[molecule.getSymbol()] = list()

    def addLiquidPhaseIon(self, molecule):
        self.liquid_phase_ions[molecule.getSymbol()] = molecule
        self.result_liquid[molecule.getSymbol()] = list()

    def sortMoleculeDict(self):
        self.gas_phase_molecules = dict(sorted(self.gas_phase_molecules.items()))
        self.liquid_phase_molecules = dict(sorted(self.liquid_phase_molecules.items()))
        self.liquid_phase_ions = dict(sorted(self.liquid_phase_ions.items()))

    def addGasPhaseReaction(self, reaction):
        self.gas_phase_reactions.append(reaction)

    def addAqueousPhaseReaction(self, reaction):
        self.aqueous_phase_reactions.append(reaction)

    def calculateReactionCoefficients(self, t, zenith_angle):
        for reaction in self.gas_phase_reactions:
            reaction.calculateReactionCoefficients(self.temperature, zenith_angle, self.average_depth)
        if self.zone == M.FIRN:
            for reaction in self.aqueous_phase_reactions:
                reaction.calculateReactionCoefficients(self.temperature, zenith_angle, self.average_depth)

        self.zenith_angle = zenith_angle

    def calculateDiffusionCoefficients(self):
        for molecule in self.gas_phase_molecules:
            v_bar = np.sqrt(8*C.R*self.temperature / (self.gas_phase_molecules[molecule].getMass() * Decimal(1E-3) * Decimal(np.pi)))  #getMass가 kg/mol이어야됨
            D_g = C.lambda_air * v_bar / 3
            delta = (C.alpha / Decimal(np.sqrt(C.alpha ** 2 + 1))) * C.lambda_surf / (2 * Decimal(np.pi))

            rho_air = (C.Pa * C.M_M) / (C.R * self.temperature)
            U_firn = (6 * C.k * rho_air * C.h * Decimal(np.sqrt(C.alpha ** 2 + 1)) * C.u_10 ** 2 * np.exp(self.average_depth / delta)) / (Decimal(np.pi) * C.mu * C.lambda_surf * C.lambda_surf * C.alpha)
            
            delta_z = Decimal(0.1)
            kappa = C.tau * D_g + U_firn * delta_z
            self.gas_phase_molecules[molecule].setDiffusionCoefficient(kappa)

    def initAqueousNumberDensity(self):
        for molecule in self.liquid_phase_molecules:
            if molecule != "H2O":
                gas_number_density = self.gas_phase_molecules[molecule].getNumberDensity()
                air_number_density = (C.Na * C.Pa)/(C.R * self.temperature * 1000000)
                partial_pressure_atm = gas_number_density / air_number_density

                K_H = self.liquid_phase_molecules[molecule].calculateHenryConstant(self.temperature)

                self.liquid_phase_molecules[molecule].setNumberDensity(C.M_to_number_density * K_H * partial_pressure_atm)

    def react(self):

        #Gamma 구하기
        for reaction in self.gas_phase_reactions:
            for molecule, coeff in reaction.input_molecules:
                Gamma = self.gas_phase_molecules[molecule].getGamma()
                dGamma = reaction.k
                for reacting_molecule, reacting_coeff in reaction.input_molecules:
                    dGamma *= np.power(self.gas_phase_molecules[reacting_molecule].getNumberDensity(), reacting_coeff)
                if dGamma > Decimal(0.0):
                    dGamma /= self.gas_phase_molecules[molecule].getNumberDensity()
                    dGamma *= coeff
                self.gas_phase_molecules[molecule].setGamma(Gamma + dGamma)
    
        for reaction in self.aqueous_phase_reactions:
            for molecule, coeff in reaction.input_molecules:
                if molecule[0] == "i":
                    Gamma = self.liquid_phase_ions[molecule].getGamma()
                    dGamma = reaction.k
                    for reacting_molecule, reacting_coeff in reaction.input_molecules:
                        if reacting_molecule[0] == "i":
                            dGamma *= np.power(self.liquid_phase_ions[reacting_molecule].getNumberDensity(), reacting_coeff)
                        else:
                            dGamma *= np.power(self.liquid_phase_molecules[reacting_molecule].getNumberDensity(), reacting_coeff)
                    if dGamma > Decimal(0.0):
                        dGamma /= self.liquid_phase_ions[molecule].getNumberDensity()
                        dGamma *= coeff
                    self.liquid_phase_ions[molecule].setGamma(Gamma + dGamma)
                else:
                    Gamma = self.liquid_phase_molecules[molecule].getGamma()
                    dGamma = reaction.k
                    for reacting_molecule, reacting_coeff in reaction.input_molecules:
                        if reacting_molecule[0] == "i":
                            dGamma *= np.power(self.liquid_phase_ions[reacting_molecule].getNumberDensity(), reacting_coeff)
                        else:
                            dGamma *= np.power(self.liquid_phase_molecules[reacting_molecule].getNumberDensity(), reacting_coeff)
                    if dGamma > Decimal(0.0):
                        dGamma /= self.liquid_phase_molecules[molecule].getNumberDensity()
                        dGamma *= coeff
                    self.liquid_phase_molecules[molecule].setGamma(Gamma + dGamma)
                

        #Production 구하기
        for reaction in self.gas_phase_reactions:
            Production = reaction.k           
            for molecule, coeff in reaction.input_molecules:
                Production *= self.gas_phase_molecules[molecule].getNumberDensity()

            for molecule, coeff in reaction.output_molecules:   
                self.gas_phase_molecules[molecule].setProduction(self.gas_phase_molecules[molecule].getProduction() + coeff * Production)
        
        for reaction in self.aqueous_phase_reactions:
            Production = reaction.k
            for molecule, coeff in reaction.input_molecules:
                if molecule == "i_O2MINUS":
                    a = 1
                if molecule[0] == "i":
                    Production *= self.liquid_phase_ions[molecule].getNumberDensity()
                else:
                    Production *= self.liquid_phase_molecules[molecule].getNumberDensity()
            
            for molecule, coeff in reaction.output_molecules:  
                if molecule == "i_O3MINUS":
                    a = 1 
                if molecule[0] == "i":
                    self.liquid_phase_ions[molecule].setProduction(self.liquid_phase_ions[molecule].getProduction() + coeff * Production)
                else:
                    self.liquid_phase_molecules[molecule].setProduction(self.liquid_phase_molecules[molecule].getProduction() + coeff * Production)

    def applyHenrysLaw(self):
        for molecule in self.liquid_phase_molecules:
            if molecule != "H2O" and self.liquid_phase_molecules[molecule].getActivity():
                H = self.liquid_phase_molecules[molecule].calculateHenryConstant(self.temperature)
                gas_molecule_number = self.gas_phase_molecules[molecule].getNumberDensity() * self.gas_volume
                liquid_molecule_number = self.liquid_phase_molecules[molecule].getNumberDensity() * self.liquid_volume
                total_molecule_number = gas_molecule_number + liquid_molecule_number
                new_liquid_molecule_number = total_molecule_number / (1 + (C.M * self.gas_volume * 1000) / (C.Na * H * self.liquid_volume))
                new_gas_molecule_number = total_molecule_number - new_liquid_molecule_number

                self.gas_phase_molecules[molecule].setNumberDensity(new_gas_molecule_number / self.gas_volume)
                self.liquid_phase_molecules[molecule].setNumberDensity(new_liquid_molecule_number / self.liquid_volume)



            

    def update(self, dt):
        # print("Depth:", self.average_depth)
        method = "Backward"
        for molecule in self.gas_phase_molecules:
            self.gas_phase_molecules[molecule].update(dt, method)

        for molecule in self.liquid_phase_molecules:
            self.liquid_phase_molecules[molecule].update(dt, method)

        for molecule in self.liquid_phase_ions:
            self.liquid_phase_ions[molecule].update(dt, method)

    def saveData(self, t):
        
        self.result_else["time"].append(t)
        self.result_else["temperature"].append(self.temperature)
        self.result_else["zenith_angle"].append(self.zenith_angle)
        self.result_else["JHONO"].append(self.gas_phase_reactions[47].k)
        
        for molecule in self.gas_phase_molecules:
            self.result_gas[molecule].append(self.gas_phase_molecules[molecule].getNumberDensity() * C.number_density_to_ppbv)

        for molecule in self.liquid_phase_molecules:
            self.result_liquid[molecule].append(self.liquid_phase_molecules[molecule].getNumberDensity() * C.number_density_to_ppbv)

        for molecule in self.liquid_phase_ions:
            self.result_liquid[molecule].append(self.liquid_phase_ions[molecule].getNumberDensity() * C.number_density_to_ppbv)

    def plotResult(self):
        self.printK()
        plt.rc('axes', labelsize=5)
        plt.rc('legend', fontsize=7)
        i = 0
        garo = 15
        sero = 10
        for molecule in self.gas_phase_molecules:
            # if molecule.find("CL") > -1:
                plt.subplot(sero, garo, i + 1)
                plt.plot(self.result_else["time"], self.result_gas[molecule], c='b')
                plt.ylabel("[ppbv]")
                plt.legend((molecule, ))
                i += 1
        for molecule in self.liquid_phase_molecules:
            # if molecule.find("CL") > -1:
                plt.subplot(sero, garo, i + 1)
                plt.plot(self.result_else["time"], self.result_liquid[molecule], c='r')
                plt.ylabel("[ppbv]")
                plt.legend((molecule, ))
                i += 1
        for molecule in self.liquid_phase_ions:
            # if molecule.find("CL") > -1:
                plt.subplot(sero, garo, i + 1)
                plt.plot(self.result_else["time"], self.result_liquid[molecule], c='g')
                plt.ylabel("[ppbv]")
                plt.legend((molecule, ))
                i += 1

        plt.subplot(sero, garo, sero * garo - 1)
        plt.plot(self.result_else["time"], self.result_else["temperature"])
        plt.subplot(sero, garo, sero * garo)
        plt.plot(self.result_else["time"], self.result_else["zenith_angle"])
        plt.show()
    
    def printK(self):
        # for reaction in self.gas_phase_reactions:
        #     print(reaction)
        for reaction in self.aqueous_phase_reactions:
            print(reaction)

    def getZone(self):
        return self.zone

    def getTemperature(self):
        return self.temperature
    
    def getAverageDepth(self):
        return self.average_depth

    def setTemperature(self, temperature):
        self.temperature = temperature
