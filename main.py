from utils.solver import Solver
import os
import sys
from decimal import Decimal
from decimal import getcontext
import numpy as np

import pickle

if __name__ == "__main__":
    getcontext().prec = 48
    os.system('cls')
    print("Hello World")

    root = "E:\\LICP\\code\\atmos_chem\\"
   
    # solver = Solver()

    # solver.readBoxDatas(root+"Boxes.xlsx")
    # solver.readElements(root+"Elements.xlsx")
    # solver.readReactions(root+"Gas_Phase_Reactions_selected.xlsx", root+"Aqueous_Phase_Reactions_selected.xlsx")


    # solver.initTemperature()
    # solver.calculateDiffusionCoefficients()
    # solver.calculateReactionCoefficients(Decimal(0))
    # solver.initAqueousNumberDensity()

    # solver.printAllBoxes()

    # solver.saveInitData()

    # t_start = 0
    # # t_end = 1 * 24 * 3600
    # t_end = 3 * 24 * 3600
    # # t_end = 160000

    # # dt_ = 60
    # dt_ = 0.0001
    # now_ = 0.0

    # dt = Decimal(dt_)
    # now = Decimal(now_)

    # while now < Decimal(t_end):
    #     solver.calculateTemperatures(now_, dt)
    #     solver.calculateDiffusionCoefficients()
    #     solver.calculateReactionCoefficients(now)

    #     solver.runReactions(now, dt)
    #     solver.applyDiffusion(dt)
    #     solver.applyHenrysLaw()

    #     solver.saveData(now)

    #     dt_ = min(20, dt_ * 1.05)
    #     now_ += dt_

    #     now = Decimal(now_)
    #     dt = Decimal(dt_)


    # # for t_ in np.arange(t_start, t_end, dt_).tolist():
    # #     # print("Time:", t_)
    # #     t = Decimal(t_)
    # #     dt = Decimal(dt_)
    # #     solver.calculateTemperatures(t_, dt)
    # #     solver.calculateDiffusionCoefficients()
    # #     solver.calculateReactionCoefficients(t)

    # #     solver.run(t, dt)
    # solver.plotImportantResults()
    # solver.plotResult(2)
    # # solver.plotResult(3)

    
    # with open(root+"Term_Project\\results\\result_box.pickle", "wb") as file:
    #     pickle.dump(solver, file)







    
    solver = None
    with open(root+"Term_Project\\results\\result_box.pickle", "rb") as file:
        solver = pickle.load(file)

    solver.plotImportantResults()