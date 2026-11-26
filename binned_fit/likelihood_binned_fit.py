#Import all of the needed modules
import pyLikelihood as pyLike
import BinnedAnalysis as ba
from BinnedAnalysis import BinnedConfig
from UpperLimits import UpperLimits
import numpy as np
import os
from os import path
from gt_apps import filter, maketime, expCube, evtbin, srcMaps
from GtApp import GtApp
expCube2= GtApp('gtexpcube2','Likelihood')

class likelihood_binned_fit:

    def __init__(self, data_path, source_name, ra, dec, 
            time_center = 790646405, delta_t = 9158400, 
            evclass = 128, evtype = 3, radius=20, 
            emin=100, emax=2000000, SC="./", model="./", zenith=90,
            TS_min_delete = -1e10, TS_min_freeze = 2, TS_min_freeze_index = 25, 
            edisp=True, optimizer="NewMinuit"):

        self.times = np.array([time_center-(delta_t/2.),time_center+(delta_t/2.)])
        self.ra = 'INDEF' # GIVE new RA if different than input file
        self.dec = 'INDEF' # GIVE new Dec if different than input file 
        self.evclass = evclass
        self.evtype = evtype
        self.rad = radius
        self.zenith = zenith
        self.emin = emin
        self.emax = emax
        self.irfs = 'P8R3_SOURCE_V3'
        self.SC = SC
        self.source = source_name
        self.model = model
        self.gal_diff = 'gll_iem_v07'
        self.iso_diff = 'iso_P8R3_SOURCE_V3_v1'                
        self.infile = data_path
        self.ra_center = ra
        self.dec_center = dec
        self.TS_min_delete = TS_min_delete
        self.TS_min_freeze = TS_min_freeze
        self.TS_min_freeze_index = TS_min_freeze_index
        self.optimizer = optimizer
        self.edisp = edisp


        #Set up some arrays to store the results
        self.IntFlux = np.zeros_like(self.times[:-1])
        self.IntFluxErr = np.zeros_like(self.times[:-1])
        self.UL = np.zeros_like(self.times[:-1])
        self.bestfit_name = []
        self.bestfit_par = []
        self.bestfit_parErr = []
        self.TS = np.zeros_like(self.times[:-1])
        self.retCode = np.zeros_like(self.times[:-1])
        self.npred = np.zeros_like(self.times[:-1])
        self.loglike = np.zeros_like(self.times[:-1])

        #Set up for alternative model
        self.IntFlux_altmodel = np.zeros_like(self.times[:-1])
        self.IntFluxErr_altmodel = np.zeros_like(self.times[:-1])
        self.bestfit_name_altmodel = []
        self.bestfit_par_altmodel = []
        self.bestfit_parErr_altmodel = []
        self.TS_altmodel = np.zeros_like(self.times[:-1])
        self.retCode_altmodel = np.zeros_like(self.times[:-1])
        self.npred_altmodel = np.zeros_like(self.times[:-1])
        self.loglike_altmodel = np.zeros_like(self.times[:-1])


    def generate_files(self):

        """This function makes all the needed files like the livetime
        cube and the exposure map."""

        #Loop through the start (times[:-1])/stop(times[1:]) times
        for i,time in enumerate(zip(self.times[:-1],self.times[1:])):

            print ("**Working on range (%f,%f)" % (time[0],time[1]))
    
            print ('***Running gtselect***')
            filter['evclass'] = self.evclass
            filter['evtype'] = self.evtype
            filter['ra'] = self.ra
            filter['dec'] = self.dec
            filter['rad'] = self.rad
            filter['emin'] = self.emin
            filter['emax'] = self.emax
            filter['zmax'] = self.zenith
            filter['tmin'] = time[0]
            filter['tmax'] = time[1]
            filter['infile'] = self.infile
            filter['outfile'] = 'LC_filtered_bin'+str(i)+'.fits'
            if(not path.exists('LC_filtered_bin'+str(i)+'.fits')):
                filter.run()
            else:
                print ("File exists.  Won't execute.")

            print ('***Running gtmktime***')
            maketime['scfile'] = self.SC
            maketime['filter'] = '(DATA_QUAL>0)&&(LAT_CONFIG==1)'
            maketime['roicut'] = 'no'
            maketime['evfile'] = 'LC_filtered_bin'+str(i)+'.fits'
            maketime['outfile'] = 'LC_filtered_gti_bin'+str(i)+'.fits'
            if(not path.exists('LC_filtered_gti_bin'+str(i)+'.fits')):
                maketime.run()
            else:
                print ("File exists.  Won't execute.")

            print ('***Running gtltcube***')
            expCube['evfile'] = 'LC_filtered_gti_bin'+str(i)+'.fits'
            expCube['scfile'] = self.SC
            expCube['outfile'] = 'LC_expCube_bin'+str(i)+'.fits'
            expCube['dcostheta'] = 0.025
            expCube['binsz'] = 1
            expCube['zmax'] = self.zenith
            if(not path.exists('LC_expCube_bin'+str(i)+'.fits')):
                expCube.run()
            else:
                print ("File exists.  Won't execute.")
            

            print ('***Running gtbin to creat countscube***')
            evtbin['evfile'] = 'LC_filtered_gti_bin'+str(i)+'.fits'
            evtbin['scfile'] = 'NONE'
            evtbin['algorithm'] ='CCUBE'
            evtbin['outfile'] ='LC_ccube_bin'+str(i)+'.fits'
            evtbin['nxpix'] = 140
            evtbin['nypix'] = 140
            evtbin['binsz'] = 0.2
            evtbin['coordsys'] = 'CEL'
            evtbin['xref'] = self.ra_center
            evtbin['yref'] = self.dec_center
            evtbin['axisrot'] = 0
            evtbin['proj'] = 'AIT'
            evtbin['ebinalg'] = 'LOG'
            evtbin['emin'] = self.emin
            evtbin['emax'] = self.emax
            evtbin['enumbins'] = 37
            if(not path.exists('LC_ccube_bin'+str(i)+'.fits')):
                evtbin.run()
            else:
                print ("File exists.  Won't execute.")
  
            print ('***Running gtexpcube2***')
            expCube2['infile'] = 'LC_expCube_bin'+str(i)+'.fits'
            expCube2['cmap'] = 'none'
            expCube2['outfile'] = 'LC_binnedexpmap_bin'+str(i)+'.fits'
            expCube2['irfs'] = 'P8R3_SOURCE_V3'
            expCube2['evtype'] = self.evtype
            expCube2['nxpix'] = 400
            expCube2['nypix'] = 400
            expCube2['binsz'] = 0.2
            expCube2['coordsys'] = 'CEL'
            expCube2['xref'] = self.ra_center
            expCube2['yref'] = self.dec_center
            expCube2['axisrot'] = 0
            expCube2['ebinalg'] = 'LOG'
            expCube2['emin'] = self.emin
            expCube2['emax'] = self.emax
            expCube2['enumbins'] = 37
            if(not path.exists('LC_binnedexpmap_bin'+str(i)+'.fits')):
                expCube2.run()
            else:
                print ("File exists.  Won't execute.")
            
            print ('***Running gtsrcmaps***')
            srcMaps['expcube'] = 'LC_expCube_bin'+str(i)+'.fits'
            srcMaps['cmap'] = 'LC_ccube_bin'+str(i)+'.fits'
            srcMaps['srcmdl'] = self.model
            srcMaps['bexpmap'] = 'LC_binnedexpmap_bin'+str(i)+'.fits'
            srcMaps['outfile'] = 'LC_srcmap_bin'+str(i)+'.fits'
            srcMaps['irfs'] = 'CALDB'
            srcMaps['evtype'] = self.evtype
            if(not path.exists('LC_srcmap_bin'+str(i)+'.fits')):
                srcMaps.run()
            else:
                print ("File exists.  Won't execute.")

            ###extra files for gammapy###

            print('***Running gtdrm***')
            os.system('gtdrm cmap=LC_srcmap_bin'+str(i)+'.fits outfile=LC_drm_bin'+str(i)+'.fits irfs='+str(self.irfs)+' expcube=LC_expCube_bin'+str(i)+'.fits bexpmap=LC_binnedexpmap_bin'+str(i)+'.fits edisp_bins=0')
            


            print('***Running gtpsf***')
            os.system('gtpsf expcube=LC_expCube_bin'+str(i)+'.fits outfile=LC_psf_bin'+str(i)+'.fits irfs='+str(self.irfs)+' ra='+str(self.ra_center)+' dec='+str(self.dec_center)+' emin='+str(self.emin)+' emax='+str(self.emax)+' nenergies=37 thetamax=30 ntheta=300 evtype='+str(self.evtype))
            
            ###



      

    def runLikelihood(self):

        """This function loops back through the files generated by the
        other function in this class and runs a likelihood anlaysis on
        them."""

        #Loop through the start (times[:-1])/stop(times[1:]) times
        for i,time in enumerate(zip(self.times[:-1],self.times[1:])):
            if i>=0:#!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                print ("**Working on range (%f,%f)" % (time[0],time[1]))
                print ('***Running likelihood analysis***')

                if self.edisp is True:
                    conf = BinnedConfig(edisp_bins=-2)
                    print("EDISP val :", conf.edisp_val())
                    
                else: conf = BinnedConfig(edisp_bins=0)

                obs = ba.BinnedObs(srcMaps='LC_srcmap_bin'+str(i)+'.fits',
                                    binnedExpMap='LC_binnedexpmap_bin'+str(i)+'.fits',
                                    expCube='LC_expCube_bin'+str(i)+'.fits',
                                    irfs=self.irfs)
                
                like = ba.BinnedAnalysis(obs,self.model,optimizer='DRMNGB')
                like.tol = 0.01

                
                for source in like.sourceNames():
                    if source==self.source:
                        paramlist = like.model[source].funcs['Spectrum'].paramNames
                        for parName in paramlist:
                            if parName!='norm' and parName!='Prefactor':
                                index_par = like.par_index(source, parName)
                                like.freeze(index_par)
                
                like.optimize(verbosity=0)
                             
                TS_delete = self.TS_min_delete

                #### Delete sources for TS<TS_delete and fix spectra slopes
                TS_freeze_sources = self.TS_min_freeze
                print ("Now fixing spectral indices for TS<",TS_freeze_sources)
                sourceDetails = {}
                for source in like.sourceNames():
                    TS = like.Ts(source)
                    sourceDetails[source] = TS
                    print (source, 'TS=', TS, ' Done.')
                        
                
                like = ba.BinnedAnalysis(obs,self.model,config=conf)
                like.tol = 0.001
                

                for source,TS in sourceDetails.items():
                        if (TS<TS_delete and source!=self.source and source!=self.gal_diff and source!=self.iso_diff):
                                print ("Deleting source ", source)
                                like.deleteSource(source)
                                      
                        elif (TS<TS_freeze_sources and source!=self.source and source!=self.gal_diff and source!=self.iso_diff):
                                print ("Fixing params for ", source)
                                paramlist = like.model[source].funcs['Spectrum'].paramNames
                                for parName in  paramlist:
                                    index_par = like.par_index(source, parName)
                                    like.freeze(index_par)

                        elif (TS>TS_freeze_sources and source!=self.source and source!=self.gal_diff and source!=self.iso_diff):
                                print ("Letting Normalization free for ", source)
                                paramlist = like.model[source].funcs['Spectrum'].paramNames
                                for parName in  paramlist:
                                    if parName!='norm' and parName!='Prefactor':
                                        index_par = like.par_index(source, parName)
                                        like.freeze(index_par)

                        # Freeze spectral params of target
                        elif (TS<self.TS_min_freeze_index and source==self.source):
                                paramlist = like.model[source].funcs['Spectrum'].paramNames
                                for parName in paramlist:
                                    if parName!='norm' and parName!='Prefactor':
                                        index_par = like.par_index(source, parName)
                                        like.freeze(index_par)
                
                # First fit with rough optimizer
                #like.optimizer = "DRMNFB"
                #optFactory = pyLike.OptimizerFactory.instance()
                #likeObj = optFactory.create(like.optimizer, like.logLike)
                #like.fit(verbosity=0,covar=False,optObject=likeObj)

                
                # Fit using the selected optmizer
                like.optimizer = self.optimizer
                optFactory = pyLike.OptimizerFactory.instance()
                likeObj = optFactory.create(like.optimizer, like.logLike)
                like.fit(verbosity=0,covar=True,optObject=likeObj)

                
                
                #### Gradually increase TS_freeze_sources
                if likeObj.getRetCode()==0:
                    print ("Convergence achieved!")
                else:                   
                    TS_freeze_sources*=2
                    while likeObj.getRetCode()!=0:

                        print ("Still no convergence. Now fixing spectral indices for TS<",TS_freeze_sources)

                        sourceDetails = {}
                        for source in like.sourceNames():
                                TS = like.Ts(source)
                                sourceDetails[source] = TS
                                print (source, 'TS=', TS, ' Done.')
                            
                        
                        like = ba.BinnedAnalysis(obs,self.model,optimizer=self.optimizer,config=conf)
                        like.tol = 0.001
                        
                        for source,TS in sourceDetails.items():
                                if (TS<TS_delete and source!=self.source and source!=self.gal_diff and source!=self.iso_diff):
                                        print ("Deleting source ", source)
                                        like.deleteSource(source)
                                          
                                elif (TS<TS_freeze_sources and source!=self.source and source!=self.gal_diff and source!=self.iso_diff):
                                        print ("Fixing params for ", source)
                                        paramlist = like.model[source].funcs['Spectrum'].paramNames
                                        for parName in  paramlist:
                                            index_par = like.par_index(source, parName)
                                            like.freeze(index_par)

                                elif (TS>TS_freeze_sources and source!=self.source and source!=self.gal_diff and source!=self.iso_diff):
                                        print ("Letting Normalization free for ", source)
                                        paramlist = like.model[source].funcs['Spectrum'].paramNames
                                        for parName in  paramlist:
                                            if parName!='norm' and parName!='Prefactor':
                                                index_par = like.par_index(source, parName)
                                                like.freeze(index_par)

                                # Freeze spectral params of target
                                elif (TS<self.TS_min_freeze_index and source==self.source):
                                        paramlist = like.model[source].funcs['Spectrum'].paramNames
                                        for parName in paramlist:
                                            if parName!='norm' and parName!='Prefactor':
                                                index_par = like.par_index(source, parName)
                                                like.freeze(index_par)
                        

                        # First fit with rough optimizer
                        like.optimizer = "DRMNFB"
                        optFactory = pyLike.OptimizerFactory.instance()
                        likeObj = optFactory.create(like.optimizer, like.logLike)
                        like.fit(verbosity=0,covar=False,optObject=likeObj)


                        # Fit using the selected opimizer
                        like.optimizer = self.optimizer
                        optFactory = pyLike.OptimizerFactory.instance()
                        likeObj = optFactory.create(like.optimizer, like.logLike)
                        like.fit(verbosity=0,covar=True,optObject=likeObj)                  

                        TS_freeze_sources*=2


                print ("Convergence achieved with TS_freeze_sources=", TS_freeze_sources)

                like.logLike.writeXml('output_model_time_bin'+str(i)+'.xml')

                paramlist = like.model[self.source].funcs['Spectrum'].paramNames             

                par_name = []
                par_val = []
                par_err = []
                

                for parName in  paramlist:
                    par_name.append(parName)
                    par_val.append(like.model[self.source].funcs['Spectrum'].getParam(parName).value())
                    par_err.append(like.model[self.source].funcs['Spectrum'].getParam(parName).error())
                    print (parName)
                    print ('value: ', like.model[self.source].funcs['Spectrum'].getParam(parName).value())
                    print ('error: ', like.model[self.source].funcs['Spectrum'].getParam(parName).error())
                
                self.bestfit_name.append(par_name) 
                self.bestfit_par.append(par_val)
                self.bestfit_parErr.append(par_err)

                self.bestfit_name = np.asarray(self.bestfit_name)
                self.bestfit_par = np.asarray(self.bestfit_par)
                self.bestfit_parErr = np.asarray(self.bestfit_parErr)

                self.IntFlux[i] = like.flux(self.source,emin=self.emin,emax=self.emax)
                self.IntFluxErr[i] = like.fluxError(self.source,emin=self.emin,emax=self.emax)
                self.TS[i] = like.Ts(self.source)
                self.retCode[i] = likeObj.getRetCode()
                self.npred[i] = like.NpredValue(self.source)
                self.loglike[i] = like.logLike.value()


                print ("Computing upper limit...")
                U = UpperLimits(like)
                if self.TS[i]>1:
                    flux_ul, pref_ul = U[self.source].compute(emin=self.emin,emax=self.emax)
                else: flux_ul, pref_ul = U[self.source].bayesianUL(emin=self.emin,emax=self.emax)

                self.UL[i] = flux_ul
               
                 
                np.savetxt("fit_results.txt", np.column_stack((self.IntFlux, self.IntFluxErr, self.UL,
                                                               self.bestfit_par, self.bestfit_parErr,
                                                               self.TS, self.retCode, self.loglike)), 
                                                               header="Flux(0.1-300GeV) Flux_error Flux_UL par_value par_Err TS conv_code Loglike")

                import matplotlib.pyplot as plt

                E = (like.energies[:-1] + like.energies[1:])/2.
                plt.figure(figsize=(6,6))
                plt.xlim((self.emin,self.emax))
                sum_model = np.zeros_like(like._srcCnts(like.sourceNames()[0]))
                for sourceName in like.sourceNames():
                    sum_model = sum_model + like._srcCnts(sourceName)
                    plt.loglog(E,like._srcCnts(sourceName),label=sourceName[1:])
                plt.loglog(E,sum_model,label='Total Model')
                plt.errorbar(E,like.nobs,yerr=np.sqrt(like.nobs), fmt='o',label='Counts')
                ax = plt.gca()
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.5, box.height])
                plt.legend(bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0.)
                plt.savefig('sum_model.pdf')

                resid = (like.nobs - sum_model)/sum_model
                resid_err = (np.sqrt(like.nobs)/sum_model)
                plt.figure(figsize=(9,9))
                plt.xscale('log')
                plt.errorbar(E,resid,yerr=resid_err,fmt='o')
                plt.axhline(0.0,ls=':')
                plt.savefig('resid.pdf')

                


                #Clean up at the end of this iteration by
                #deleting some objects and incrementing the
                #bin start and stop times as well as the bin number
                del likeObj
                del like
                del obs

