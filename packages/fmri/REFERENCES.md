# References

- The gamma delays, dispersions, onset, and undershoot ratio in `spm_canonical` follow SPM12's defaults. The QVR basis gives a continuous response and its integral. SPM12 normalizes its sampled kernel after downsampling. [`spm_hrf.m`, SPM12 r7771](https://github.com/spm/spm12/blob/r7771/spm_hrf.m)
- The hemodynamic state equations in SPM12 provide a reference for the flow and balloon components. SPM12 represents flow, volume, and deoxyhemoglobin in log coordinates. The QVR components express their rates in the corresponding positive coordinates. [`spm_fx_fmri.m`, SPM12 r7771](https://github.com/spm/spm12/blob/r7771/spm_fx_fmri.m)
- The revised BOLD readout and its 1.5 T constants follow the SPM12 output equation. `fmri.vascular.readout` exposes the signal ratio directly and expresses the resting blood volume as a fraction. [`spm_gx_fmri.m`, SPM12 r7771](https://github.com/spm/spm12/blob/r7771/spm_gx_fmri.m)
