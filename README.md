# ROV Predictive Disturbance Rejection Playground

MATLAB simulation playground for station keeping of a Remotely Operated Vehicle (ROV, based on the BlueROV2) in wave-dominated environments. The vehicle is simulated in 3DOF (surge, heave, pitch) under wave disturbances derived from Linear Wave Theory (LWT), with vehicle state estimation included via an Extended Kalman Filter (EKF). Three controllers are provided:

| Launchpad | Controller |
|---|---|
| `launchpads/pid_simulation.m` | Cascaded PID (baseline, no disturbance preview) |
| `launchpads/dswp_ff_simulation.m` | Cascaded PID + feedforward disturbance compensation | 
| `launchpads/dswp_mpc_simulation.m` | (Non)linear MPC with disturbance preview over the prediction horizon | 

For the feedforward and MPC launchpads, wave elevation is measured at a location upstream of the vehicle and a Deterministic Sea Wave Predictor (DSWP) forecasts the wave field at the vehicle, from which the incoming disturbances are estimated. The wave disturbance model was validated experimentally in [4] and [5].

## Requirements

- MATLAB (tested with R2026b)
- Communications Toolbox (`awgn`, used to add measurement noise in the DSWP launchpads)
- [CasADi](https://web.casadi.org/) for the MPC launchpad. The Windows version at the time of upload is included in `windows_casadi/` to avoid version issues; on Linux/macOS install CasADi for your platform and add it to the path.

## Running

Open any of the launchpads in MATLAB and run it. Each launchpad adds the required project folders to the path itself, so no setup is needed.

At the start of each run you are asked whether to output a GIF animation of the vehicle motion (`test.gif`, written to the current folder). Answering `n` (default) only produces the summary plots, which is considerably faster. When run with `matlab -batch` no prompt is shown and only the plots are produced.

Simulation progress is printed as `timestep: k`. The DSWP launchpads only begin control after `t_measure` (300 s), once enough wave measurements have been collected.

At the end of each run the performance metrics are printed (and stored in `metrics`): RMSE and maximum absolute pose error relative to the reference, and the mean estimated power consumption (`misc/thruster_power.m`). For the DSWP launchpads these are evaluated over the controlled period only, and an additional figure compares the predicted and actual disturbance forces.

## Main settings

Set at the top of each launchpad:

- `dt`, `t` – timestep and simulation time
- `robot_pose`, `ref_pose` – initial and desired vehicle pose `[x; z; theta]`
- `dx`, `t_measure` – distance of the wave measurement upstream of the vehicle and measurement time before prediction starts (DSWP launchpads)
- `brov2.N` – MPC prediction horizon (MPC launchpad)
- `setting` – `"nlin"` for the nonlinear MPC (`setup_nlp.m`) or `"lin"` for the linearised MPC (`setup_lp.m`)
- `timing_error`, `random_timing_error` – robustness testing: a fixed timing error (s) applied to the disturbance prediction, or a random one drawn from [0, 1) s at each timestep (DSWP launchpads)

Other options:

- **Second-order waves:** commented-out alternative lines throughout the launchpads and `wave_funcs/` switch to the 2nd-order wave model.
- **Sea states:** alternative JONSWAP sea states can be selected (or added) in the `*load_waves.m` files.
- **Vehicle parameters:** geometry, hydrodynamics, controller gains and EKF settings are in `misc/load_robot.m`.

## Repository structure

```
launchpads/      simulation entry points
control_funcs/   controllers, MPC setup (CasADi), vehicle dynamics, EKF
wave_funcs/      wave loading, DSWP, particle kinematics, disturbance estimation
misc/            vehicle parameters and helper functions (incl. functions from the MSS toolbox, T. I. Fossen)
legacy/          unused functions kept for reference (not on the path)
windows_casadi/  bundled CasADi for Windows
```

## Relevant Publications (reverse chronological order)

[1] **K. L. Walker**, L.-B. Jordan and F. Giorgio-Serchi, "Nonlinear model predictive dynamic positioning of a remotely operated vehicle with wave disturbance preview", *The International Journal of Robotics Research*, vol. 44, no. 6, pp. 932-951, May 2025. ([doi:10.1177/02783649241286909](https://doi.org/10.1177/02783649241286909)).

[2] **K. L. Walker** and F. Giorgio-Serchi, "Disturbance Preview for Non-Linear Model Predictive Trajectory Tracking of Underwater Vehicles in Wave Dominated Environments", *IEEE/RSJ International Conference on Intelligent Robots and Systems (IROS)*, Detroit, pp. 6169-6176, Oct. 2023. ([doi:10.1109/IROS55552.2023.10341695](https://doi.org/10.1109/IROS55552.2023.10341695), [arXiv](https://arxiv.org/abs/2307.14834))

[3] **K. L. Walker**, A. A. Stokes, A. Kiprakis and F. Giorgio-Serchi, "Feed-forward Disturbance Compensation for Station Keeping in Wave-dominated Environments", *OCEANS 2023 - Limerick*, pp. 1-7, June 2023. ([doi:10.1109/OCEANSLimerick52467.2023.10244350](https://doi.org/10.1109/OCEANSLimerick52467.2023.10244350), [arXiv](https://arxiv.org/abs/2304.05222))

[4] R. Gabl, T. Davey, Y. Cao, Q. Li, B. Li, **K. L. Walker**, et al., "Hydrodynamic loads on a restrained ROV under waves and current", *Ocean Engineering*, vol. 234, 109279, Aug. 2021. ([doi:10.1016/j.oceaneng.2021.109279](https://doi.org/10.1016/j.oceaneng.2021.109279))

[5] **K. L. Walker**, R. Gabl, S. Aracri, Y. Cao, A. A. Stokes, A. Kiprakis and F. Giorgio-Serchi, "Experimental Validation of Wave Induced Disturbances for Predictive Station Keeping of a Remotely Operated Vehicle", *IEEE Robotics and Automation Letters*, vol. 6, no. 3, pp. 5421-5428, July 2021. ([doi:10.1109/LRA.2021.3075662](https://doi.org/10.1109/LRA.2021.3075662))
