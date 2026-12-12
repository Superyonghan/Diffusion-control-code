% Run from this folder, or use run('/absolute/path/to/run_all.m').
matlabFolder=fileparts(mfilename('fullpath'));
previousFolder=pwd;
restoreFolder=onCleanup(@() cd(previousFolder));
cd(matlabFolder);
export_data;
plot_results;
clear restoreFolder;
