# TP413 – Cabin environment of the Rosenbauer PANTHER 6x6

Project for the course **TP413 Cabin Environment of Military Platforms** (Royal Military Academy, 178 Pol, 2026-2027),
Col. Janssens and Mr. Degreef.

Group: Kerkhofs Sander, Michotte Aurélien, Sow Boubacar, Van Eenoo Meindert.

Steady-state energy balance of the crew cab of the Rosenbauer PANTHER 6x6 airport firefighting vehicle of the
Belgian Air Force: required cooling and heating power, ventilation and recirculation, and sizing of the duct system.

## What the code does

For a cooling case and a heating case it computes:

1. the energy balance of each of the 19 walls and windows of the cab
   (absorbed and transmitted sun, outside convection, infrared radiation to sky and ground, conduction, inside convection)
2. the sensible and latent heat of the six occupants (PW5 method) and the mean radiant temperature
3. the energy and water balance of the cabin air → required supply temperature
4. if that temperature is outside 10–40 °C: supply temperature fixed at the limit, larger flow, recirculation
5. the power of the heat exchanger (evaporator or heater), the condensate and the cabin humidity
6. the pressure drops of the duct system (6 outlets) and the fan power (`duct_system.jl`)

The convection regime of each surface (natural, mixed or forced) is chosen with the Richardson number, and every
correlation is checked against its validity range. The program prints the residual of every balance.

## Files

| File | Content |
|---|---|
| `panther_6x6.jl` | **The file to run.** Cab geometry, wall constructions, occupants, the two design cases and the printing of the results. All inputs are here. |
| `cabin_model.jl` | The physics: moist air, convection correlations, surface balance, occupants, ventilation. Contains no vehicle data. |
| `duct_system.jl` | Duct sizing, pressure drops, balancing dampers and fan power (cooling case flow). |
| `validation_pw4.jl` | Runs the same model on PW4 Ex. 4.2 and compares with the worked solution. |
| `Project.toml` | Julia packages needed (CoolProp, Printf). |

## How to run

Julia 1.10 or newer:

```
julia --project=. -e "using Pkg; Pkg.instantiate()"    # once, installs CoolProp
julia --project=. panther_6x6.jl
julia --project=. duct_system.jl
julia --project=. validation_pw4.jl
```

In VS Code: open a file and use "Julia: Execute active File in REPL".

## Design cases

| | Cooling | Heating |
|---|---|---|
| Outside air | 43.5 °C, 15 % RH | 0 °C, 80 % RH |
| Situation | stand-by, standing still, solar noon 21 June (50.8° N), 1000 W/m² | night, driving at 80 km/h, clear sky |
| Cabin target | 22 °C | 20 °C |
| Occupants | 6 seated | driver + 5 seated |
| Fresh air | 0.57 m³/min per person (MIL-STD-1472F) | idem |

## Main results

| | Cooling | Heating |
|---|---|---|
| Heat through walls and glass | +2993 W | −1287 W |
| Supply temperature | 10.0 °C | 28.4 °C |
| Supply flow | 13.8 m³/min (78 % recirculated) | 3.8 m³/min (no recirculation) |
| Cabin relative humidity | 51 % | 30 % |
| CO₂ in the cabin | 770 ppm | 890 ppm |
| **Heat exchanger power** | **−5.35 kW** | **+2.10 kW** |
| Fan (ducts + AHU) | 271 Pa, ≈ 160 W electrical | low speed |

Sign convention: a heat flow is positive when it flows towards the cabin.

## Main assumptions

Steady state, no air leakage, no engine heat, no diffuse sun, natural convection on all inside surfaces,
no radiation between the inside surfaces, one uniform cabin air temperature. All inputs are estimates
and can be changed in `panther_6x6.jl`.

## Theory

The theory is not repeated here. The report explains the method and refers to the TP413 course notes and the
formularium for every correlation that is used.

