export CERISSE_CONDA_EXE="$(conda info --base)/bin/conda"
solver=/home/tfd/snavarro/work/cerisse/exm/production/turbulent_channel/channel-weno5-none-supersonic3d.gnu.MPI.CUDA.ex

condor_submit hermes2-a100.sub "solver=$solver" mode=full
