!-------------------------------------------------------------------------------------------------
!User-defined module for a rectangular tapered wing with linear twist implemented using ALM
!Stages of the Implementation:
!1. Define the geometry of the wing and the actuator positions
!2. Initialise ALM Positions and read polar data
!3. Register ALM Fields and initialise kernel normalisation
!4. Compute local velocity, AoA and interpolate polar 
!5. Calculate aerodynamic forces
!6. Spread forces back to the mesh using gaussian kernel
!7. Check global force conservation
!--------------------------------------------------------------------------------------------------
