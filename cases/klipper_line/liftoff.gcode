; Lift-off test: lay 5 mm of the M4 line, pause 0.2 s, then lift the nozzle 4.5 mm at 20 mm/s so the
; hanging thread pulls up on the contacts it has just made
G28
G90
M83
G1 Z1.5 F600
G1 X50 Y50 F6000
G4 P200
G1 X55 Y50 E1.3585 F540
G4 P200
G1 Z6 F1200
G1 Z10 F600
G1 X100 Y60 F6000
