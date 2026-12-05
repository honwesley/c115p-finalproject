ECE C115P Final Project - honwesley (Wesley Hon, UID 206 657 171, honwesley@g.ucla.edu)
12 V -> 1 V, 100 A point-of-load converter: 5-phase interleaved synchronous buck, 600 kHz,
EPC2067 (HS and LS), 2 x L4 in parallel per phase, 5 x C2.
Calculated efficiency at 100 A: 91.08 %   Total cost: $32.30   Passive volume: 594 mm^3

SOFTWARE
  PLECS Standalone 5.0.10 (64-bit) with the official EPC PLECS library v1.0.0.
  Before opening the models: PLECS > Preferences > Thermal > add the EPC library root folder
  (the folder containing info.xml) to the thermal-description search path, click Refresh.

FILES
  plecs/final5phase.plecs            Graded open-loop model with the full loss measurement.
  plecs/final5phase_closedloop.plecs Extra credit: closed-loop control + 50->100->50 A load step.
  calc/procedure_budget.py           7-category loss budget + efficiency from the PLECS readings.
  calc/analytical_datasheet.py       Datasheet-only analytical estimate vs procedure.
  calc/loss_calculator.py            Design sweep / calibrated calculator (used to pick the design).
  calc/plot_procedure.py, calc/plot_switching_sequence.py   Report figures.
  report/report.pdf                  Report.
  figures/                           Measured waveforms (100 A steady state, load step) and report figures.

1) STEADY STATE + LOSS PROCEDURE (plecs/final5phase.plecs)
  a. Simulation > Simulation parameters > Initialization: set Io to 10, 25, 50, 75 or 100.
     Io selects the duty cycle (Dtab) and the load resistor Rload = 1/Io automatically.
  b. Simulation > Analysis tools > "Steady-State Analysis" > Start analysis.
     Settings (already saved): periodic, system period Tavg = 100/fsw (166.7 us = 100*T_rep),
     5 init periods, relative tolerance 1e-6, max 20 iterations, show final 2 periods.
     It converges in 3 iterations (electrical + thermal steady state).
  c. Read the displays (all averaged over Tavg by Periodic Average / Periodic Impulse Average):
       HS/LS Switch P1..P5  : Tj, conduction power (Pc.tot), switching power (Pon, Poff, Psw.tot), per FET
       I_DC (A), I_rms (A)  : per-phase inductor current (each L4 carries half)
       iC,rms (A)           : output capacitor bank rms current (5 x C2, P = ESR*<i^2>/5)
       Pout (W)             : <v_o * i_o>
     Ignore the EPC example's "Input Power"/"Efficiency" displays (P1 only, raw port powers).
  d. Enter the readings in calc/procedure_budget.py (MEAS table, already filled for all loads)
     and run:  python3 calc/procedure_budget.py   -> loss table, efficiency, procedure_results.csv
  e. Waveforms at 100 A: Output scope (load current, load voltage / ripple), Phase Currents scope.

2) EXTRA CREDIT (plecs/final5phase_closedloop.plecs)
  Io = 50 in the init code. Press Run (normal transient, stop time 600 us; NOT the steady-state tool).
  A 20 mOhm resistor is switched across the load at 200 us and removed at 400 us (50 -> 100 -> 50 A).
  The Output scope shows the load current and the regulated output voltage.
  Controller parameters (Vref, D0, Kc, zeros/poles, Gc_num, Gc_den) are in the init code.
