"""VTP2: simulator for viscous thread printing.

Discrete viscoelastic rods (Discrete Elastic Rods family) with barrier contact
(IPC Toolkit), advanced by one implicit Newton solve per time step.
"""
import jax

jax.config.update("jax_enable_x64", True)

__version__ = "0.1.0"
