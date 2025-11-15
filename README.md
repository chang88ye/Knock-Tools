# Knock-Tools

Knock-Tools is a set of tools for identifying genetic modification strategies for metabolic engineering design. It is based on genome-scale metabolic models (GSMM), and contains single-objective OptKnock/OptYield, and multi-objective M-OptKnock/M-OptYield

# Getting Started
These instructions will get you a copy of the project up and running on your local machine for development and testing purposes. 

Prerequisites
  - MATLAB2018b and later
  - cobratoolbox (latest version: 3.0)
  - Gurobi8.0 above (or other software packages containing LP and ILP solvers)
  
Note: you need to use the new solveCobraMILP.m to replace the one in cobratoolbox if your solver is gurobi.

# Installation
1, Download the whole Knock-Tools package directly from this repository or clone using

$ git clone --depth=1 https://github.com/Chang88ye/Knock-Tools.git Knock-Tools

2, Launch MATLAB and change the working directory to Knock-Tools

3, Run a toy example that maximises succinate production from the E. coli core model
>> example.m

4, If you want to apply Knock-Tools to other genome-scale models for different products, just change target product and GSMMs (freely available from BIGG Models) in the example. 

# License
Released under the MIT license. All included network models provided under their respective licenses.
