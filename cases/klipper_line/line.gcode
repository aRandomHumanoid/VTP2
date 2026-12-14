; M4 single line through the real planner: nozzle 1.5 mm above the bed, 9 mm/s along X,
; 0.2717 mm of 1.75 mm filament per mm of travel = 30 mm/s out of a 0.5 mm thread (V* = 0.3)
G28
G90
M83
G1 Z1.5 F600
G1 X50 Y50 F6000
G4 P200
G1 X70 Y50 E5.434 F540
G1 Z10 F600
G1 X100 Y60 F6000
