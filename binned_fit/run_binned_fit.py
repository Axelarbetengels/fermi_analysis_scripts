import matplotlib.pyplot as plt
import numpy as np 
from likelihood_binned_fit import likelihood_binned_fit
from UpperLimits import UpperLimits
import IntegralUpperLimit as IUL
from BinnedAnalysis import *
import glob
import os
import multiprocessing
from contextlib import redirect_stdout, redirect_stderr
import traceback
import xml.etree.ElementTree as ET

## SETTINGS

time_center = 805766405
delta_t = 15*24*60*60 # 15 days interval
evclass = 128
evtype = 3
radius = 20
emin = 100 
emax = 1000000
zenith = 90
TS_min_freeze = 25
TS_min_freeze_index = 16
apply_edisp = True

source_list = np.load("../sources/sources_dictionary.npy", 
        allow_pickle=True)


def run_fit(source_info):
    
    original_dir = os.getcwd()
    os.makedirs("./"+source_info[0], exist_ok=True)
    log_file = os.path.join("./"+source_info[0], source_info[0]+"analysis_log.txt")

    # Save original stdout/stderr file descriptors
    stdout_fd = os.dup(1)
    stderr_fd = os.dup(2)
    print (log_file)
    try:
        with open(log_file, "w") as f:

            # Redirect OS-level stdout/stderr
            os.dup2(f.fileno(), 1)
            os.dup2(f.fileno(), 2)
          
            try:
                os.chdir("./"+source_info[0])
                
                source_name = str(source_info[2]).strip()
                ra = source_info[4]
                dec = source_info[5]

                data_path = "../../sources/"+source_info[0]+"/Data/"+source_info[0]+".txt"
                SC = glob.glob("../../sources/" + source_info[0] + "/Data/*SC00.fits")[0]
                if apply_edisp==True:
                    model = "../../sources/"+source_info[0]+"/source_model/source_model_"+source_info[0]+"_edisp_enabled.xml"
                else:
                    model = "../../sources/"+source_info[0]+"/source_model/source_model_"+source_info[0]+".xml"
                
                sed_files = likelihood_binned_fit(data_path=data_path, source_name=source_name, ra=ra, dec=dec,
                                time_center=time_center, delta_t=delta_t, evclass=evclass, evtype=evtype, radius=radius, zenith=zenith, 
                                emin=emin, emax=emax, SC=SC, model=model, TS_min_freeze=TS_min_freeze, TS_min_freeze_index=TS_min_freeze_index, 
                                edisp=apply_edisp)

                print ('Generating files necessary for the SED...')
                sed_files.generate_files()
                print ('Perform Likelihood fit in each time bin...')

                sed_files.runLikelihood()

                print ('CONVERGENCE RES: ', sed_files.retCode)
                print ('TS: ', sed_files.TS)
                print ('f/ferr: ', sed_files.IntFlux/sed_files.IntFluxErr)
                print ('npred/sqrt(npred): ',  sed_files.npred / np.sqrt(sed_files.npred))
                print ('Loglike = ',  sed_files.loglike)


                print ('FLUX:', sed_files.IntFlux, 'Error:', sed_files.IntFluxErr)
                print ('Parameter name:', sed_files.bestfit_name)
                print ('Parameter value:', sed_files.bestfit_par)
                print ('Parameter value error:', sed_files.bestfit_parErr)
                print ('Loglikelihood value:', sed_files.loglike)

            except Exception as e:
                print("\n" + "=" * 80)
                print("PYTHON EXCEPTION")
                print("=" * 80)
                print(f"{type(e).__name__}: {e}")
                traceback.print_exc()

                print("=" * 80)
                print("END EXCEPTION - TRYING WITH MINUIT OPTIMIZER INSTEAD OF NEWMINUIT")
                print("=" * 80)
                
                try:
                    sed_files = likelihood_binned_fit(data_path=data_path, source_name=source_name, ra=ra, dec=dec,
                                                time_center=time_center, delta_t=delta_t, evclass=evclass, evtype=evtype, radius=radius, zenith=zenith,
                                                emin=emin, emax=emax, SC=SC, model=model, TS_min_freeze=TS_min_freeze, 
                                                TS_min_freeze_index=TS_min_freeze_index, edisp=apply_edisp, optimizer="MINUIT")
                    sed_files.runLikelihood()
                
                    print ('CONVERGENCE RES: ', sed_files.retCode)
                    print ('TS: ', sed_files.TS)
                    print ('f/ferr: ', sed_files.IntFlux/sed_files.IntFluxErr)
                    print ('npred/sqrt(npred): ',  sed_files.npred / np.sqrt(sed_files.npred))
                    print ('Loglike = ',  sed_files.loglike)
                    print ('FLUX:', sed_files.IntFlux, 'Error:', sed_files.IntFluxErr)
                    print ('Parameter name:', sed_files.bestfit_name)
                    print ('Parameter value:', sed_files.bestfit_par)
                    print ('Parameter value error:', sed_files.bestfit_parErr)
                    print ('Loglikelihood value:', sed_files.loglike)
                

                except Exception as e2:
                    print("\n" + "=" * 80)
                    print("MINUIT ALSO FAILED")
                    print("=" * 80)
                    print(f"{type(e2).__name__}: {e2}")
                    traceback.print_exc()

                    # Genuine Error                          
                    raise

            finally:
                os.chdir(original_dir)

    finally:
        # Restore stdout/stderr
        os.dup2(stdout_fd, 1)
        os.dup2(stderr_fd, 2)

        os.close(stdout_fd)
        os.close(stderr_fd)  

print ("Runing the fit on: ")
print (source_list)
fit_parallel = multiprocessing.Pool(processes=30)
fit_parallel.map(run_fit, source_list)





