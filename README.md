In order to download data, go to the ''sources'' directory and run 'python download_data.py' after having edited the file with the sources of your interest.
It will download the data from within the specified the ROI, time range and energy band for the list of sources you provided. A XML source model will be created using the make4FGLxml.py tool for each source. The details on how the source model is created are stored in create_source_model.sh.

Then go to ''binned_fit'' to run the binned likelihood fit. For this, simply run 'python run_binned_fit.py'. The detail of your analysis settings should be specified in the first lines of the scripts.

The utils directory contains the 4FGL-DR4 catalogue and the make4FGLxml.py tool necessary to generate the source model.
