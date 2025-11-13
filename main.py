import math
import matplotlib.pyplot as plt

class Element:

    def __init__(self, E, I, L, y_observe, E_observe, X_beg):
                                              #DESCRIPTION                                                   UPDATE METHOD
        self.E              = E               #youngs modulus in [Pa]                                        const
        self.I              = I               #second area moment of inertia [m^4]                           const
        self.L              = L               #beam element length [m]                                       const
        self.y_observe      = y_observe       #distance from neutral axis, of layer of interest              const
        self.E_observe      = E_observe       #laminate component E, of laminate layer of interest           const
        self.theta          = 0               #beam beginning polar angle [rad]                              update_geometry()
        self.X_beg          = X_beg           #beam beginning X cartesian coordinate [m]                     update_geometry()
        self.Y_beg          = 0               #beam beginning Y cartesian coordinate [m]                     update_geometry()
        self.X_end_straight = X_beg + L       #beam end X cartesian coordinate, assumed straight [m]         update_geometry()
        self.Y_end_straight = 0               #beam end Y cartesian coordinate, assumed straight [m]         update_geometry()
        self.F_end_neighbor = 0               #reacted force magnitude   from next element, if any [N]       inherit_internal_load()
        self.nu             = 0               #reacted force polar angle from next element, if any [rad]     inherit_internal_load()
        self.F_end_external = 0               #applied external force magnitude   at element tip [N]         update_external_load()
        self.eta            = 0               #applied external force polar angle at element tip [rad]       update_external_load()
        self.F_end_total    = 0               #total/resultant force magnitude   at element tip [N]          response()
        self.tau            = 0               #total/resultant force polar angle at element tip [rad]        response()
        self.F_beg_total    = 0               #reacted force magnitude   at element root [N]                 response()
        self.beta           = 0               #reacted force polar angle at element root [rad]               response()
        self.M_end_neighbor = 0               #reacted moment for next element [Nm]                          inherit_internal_load()
        self.M_end_external = 0               #applied moment at element tip [Nm]                            update_external_load()
        self.M_end_total    = 0               #total/resultant moment at element tip [Nm]                    response()
        self.M_beg_total    = 0               #reacted moment at element root [Nm]                           response()
        self.M_avg          = 0               #average internal moment inside of this element [Nm]           response()
        self.R_curvature    = 0               #average radius of curvature of this element [m]               response()
        self.F_shear        = 0               #shear component of internal forces [N]                        response()
        self.F_axial        = 0               #axial component of internal forces [N]                        response()
        self.dtheta         = 0               #incremental deflection angle [rad]                            response()
        self.theta_next     = 0               #tip side neighbor inherits this [rad]                         response()
        self.magnitude_next = 0               #tip side neighbor derives starting position from this         response()
        self.X_end_curved   = 0               #beam end X cartesian coordinate, assumed curved [m]           update_geometry()
        self.Y_end_curved   = 0               #beam end Y cartesian coordinate, assumed curved [m]           update_geometry()
        self.stress_observed= 0               #stress at the y_observed for laminate material E_observed [Pa]response()

    def update_geometry(self, theta_next_from_left, X_end_curved_from_left, Y_end_curved_from_left):
        # Updates: theta, X_beg, Y_beg, X_end_straight, Y_end_straight, X_end_curved, Y_end_curved
        # call when propogating deflections
        self.theta = theta_next_from_left
        self.X_beg = X_end_curved_from_left
        self.Y_beg = Y_end_curved_from_left
        self.X_end_straight = self.X_beg + self.L * math.cos(self.theta)
        self.Y_end_straight = self.Y_beg + self.L * math.sin(self.theta)

        # X_end_curved and Y_end_curved are derived from polar conversion of dtheta/2 and magnitude_next, added to self.X_beg and self.Y_beg
        tangent_chord_angle = self.theta + self.dtheta / 2
        self.X_end_curved = self.X_beg + self.magnitude_next * math.cos(tangent_chord_angle)
        self.Y_end_curved = self.Y_beg + self.magnitude_next * math.sin(tangent_chord_angle)

    def update_external_load(self, F_end_external, eta, M_end_external):
        # Updates: F_end_external, eta, M_end_external
        self.F_end_external = F_end_external
        self.eta = eta
        self.M_end_external = M_end_external
    
    def inherit_internal_load(self, F_end_neighbor, nu, M_end_neighbor):
        # Updates: F_end_neighbor, nu, M_end_neighbor
        self.F_end_neighbor = F_end_neighbor
        self.nu = nu
        self.M_end_neighbor = M_end_neighbor
    
    def add_polar_vectors(self, mag1, ang1, mag2, ang2):
        # returns resultant of two vectors
        x1 = mag1 * math.cos(ang1)
        y1 = mag1 * math.sin(ang1)
        x2 = mag2 * math.cos(ang2)
        y2 = mag2 * math.sin(ang2)
        x = x1 + x2
        y = y1 + y2
        mag = math.sqrt(x**2 + y**2)
        ang = math.atan2(y, x)
        return mag, ang

    def response(self):
        # Updates: F_end_total, tau, F_beg_total, beta, M_end_total, M_beg_total, M_avg, R_curvature, F_shear, F_axial, dtheta, theta_next, magnitude_next
        # call when propogating statics
        
        # F_end_total = resultant of F_neighbor and F_external
        self.F_end_total, self.tau = self.add_polar_vectors(self.F_end_neighbor, self.nu, self.F_end_external, self.eta)

        # F_beg_total is equal and opposite to F_end_total
        self.F_beg_total = self.F_end_total
        self.beta = self.tau + math.pi

        # M_end_total = M_neighbor + M_external
        self.M_end_total = self.M_end_neighbor + self.M_end_external

        # F_shear is equal to the orthoganal component of F_end_total to the beam's direction (theta)
        # F_axial is equal to the parallel   component of F_end_total to the beam's direction (theta)
        self.F_shear = self.F_end_total * math.sin(self.tau - self.theta) * -1  # sign convention, section right side of this beam
        self.F_axial = self.F_end_total * math.cos(self.tau - self.theta)       # tension is positive sign convention

        # M_beg_total = M_end_total + accumulated moment from shear * dL
        self.M_beg_total = self.M_end_total + self.L * self.F_shear * -1        # sign convention, frown is negative

        # we use average internal moment for curvature derivation
        self.M_avg = (self.M_beg_total + self.M_end_total) / 2

        # get stress
        self.stress_observed = (self.E_observe/self.E) * (self.M_avg * self.y_observe) / self.I

        # R_curvature = E * I / M_avg
        if self.M_avg == 0:
            self.R_curvature = float('inf')
        else:
            self.R_curvature = self.E * self.I / self.M_avg

        # dTheta, angle of the arc section
        self.dtheta = self.L / self.R_curvature 

        # theta_next, for the next element beginning
        self.theta_next = self.theta + self.dtheta                  #TODO TODO TODO this is an accumulator that must be eliminated
        # === DEBUG PRINT: 3-line breakdown of theta_next ===
        #print(f"  [theta_next] start theta   : {self.theta:>12.8f} rad")
        #print(f"  [theta_next] + dtheta      : {self.dtheta:>12.8f} rad")
        #print(f"  [theta_next] = theta_next  : {self.theta_next:>12.8f} rad")
        # ===================================================

        # magnitude_next = 2*R_curvature*sin(dtheta/2)
        self.magnitude_next = 2 * self.R_curvature * math.sin(self.dtheta / 2)





class Model:

    def __init__(self, d_geo_conv, theta_geo_conv, d_tar_conv, theta_tar_conv, Kp_F_mag, Kp_F_ang, Kp_M):
                                                        #           DESCRIPTION                                                                     UPDATE METHOD
        self.mesh                           = []                    # derived   list of elements                                                    append_beam, statics(), deflections(), increament_load()
        self.F_magnitudes                   = []                    # derived   external load magnitudes                                            iterate_load()
        self.F_angles                       = []                    # derived   external load angles                                                iterate_load()
        self.Ms                             = []                    # derived   external moments                                                    iterate_load()
        self.X_targets                      = []                    # derived   list X coords   that solver converge beam tip on, may be empty      assess_convergence()
        self.Y_targets                      = []                    # derived   list Y coords   that solver converge beam tip on, may be empty      assess_convergence()
        self.theta_targets                  = []                    # derived   list tip angles that solver converge beam tip on, may be empty      assess_convergence()
        self.d_geometric_convergence        = d_geo_conv            # init      tip deflection convergence criteria                                 const
        self.theta_geometric_convergence    = theta_geo_conv        # init      tip deflection convergence criteria                                 const
        self.d_target_convergence           = d_tar_conv            # init      tip deflection convergence criteria                                 const
        self.theta_target_convergence       = theta_tar_conv        # init      tip deflection convergence criteria                                 const
        self.length_current                 = 0                     # dervied   [m] we update this as we append beam segments                       append_beam()
        self.Kp_F_magnitude                 = Kp_F_mag              # init      targeted solver gain [N/m] example
        self.Kp_F_angle                     = Kp_F_ang              # init      targeted solver gain [rad/rad] example
        self.Kp_M                           = Kp_M                  # init      targeted solver gain [Nm/rad] example

    def append_beam(self, E, I, L_segment, L_element, y_observe, E_observe):
        # adds a section of defined beam to our mesh
        #                                     DESCRIPTION                                                   
        #                     E               youngs modulus in [Pa]                                        
        #                     I               second area moment of inertia [m^4]                           
        #                     L               beam element length [m]                                       
        #                     y_observe       distance from neutral axis, of layer of interest              
        #                     E_observe       laminate component E, of laminate layer of interest           
        #                     X_beg           beam beginning X cartesian coordinate [m]                     

        # discretize this segment, build mesh element-by-element
        for _ in range(int(L_segment / L_element)):
            self.mesh.append(Element(E=E, I=I, L=L_element, y_observe=y_observe, E_observe=E_observe, X_beg=self.length_current))
            self.length_current += L_element
            self.F_magnitudes.append(0)     # beam segments are initialized with 0 load
            self.F_angles.append(0)
            self.Ms.append(0)
                
    def apply_downward_tip_force(self, F):
        # applies a downward tip force at the end of the beam
        # overwrites
        self.F_magnitudes[-1] = F
        self.F_angles[-1] = -math.pi / 2

    def apply_tip_moment(self, M):
        # applies a downward tip force at the end of the beam
        # overwrites
        self.Ms[-1] = M

    def statics(self):
        # from tip --> root, on each el
        #   update external loads
        #   calculate static equilibrium on this element, response() 
        #   remember F_beg, Beta, M_beg
        #   if left neighbor exists, left neighbor inherits ^^^
        #   next index

        for i in range(len(self.mesh) - 1, -1, -1):
            el = self.mesh[i]
            el.update_external_load(self.F_magnitudes[i], self.F_angles[i], self.Ms[i])
            el.response()
            if i > 0:
                self.mesh[i - 1].inherit_internal_load(el.F_beg_total, el.beta + math.pi, el.M_beg_total)

    def deflections(self):
        # from root --> tip, on each el
        #   update_geometry() of this el, based on the deflected geometry from the left side neighbor
        #       theta_next
        #       X_end_curved
        #       Y_end_curved

        self.mesh[0].update_geometry(0, 0, 0)  # need this to calculated curved end points

        theta_accumulator = 0
        for i in range(1, len(self.mesh)):
            theta_accumulator += self.mesh[i-1].dtheta
            self.mesh[i].update_geometry(theta_accumulator, self.mesh[i-1].X_end_curved, self.mesh[i-1].Y_end_curved)

    def plot_deflection(self, title=None, iter_num=None, delta_tip=None, show=True):
        """
        Plot the current deflected shape of the cantilever beam.
        Parameters
        ----------
        title : str, optional
            Custom title. If None, auto-generated.
        iter_num : int, optional
            Current iteration number (for animation/debug).
        delta_tip : float, optional
            Tip displacement change (for convergence display).
        show : bool, default True
            Call plt.show() at the end (set False for subplots or animation).
        """
        # Collect deflected shape
        x_def = [self.mesh[0].X_beg]
        y_def = [self.mesh[0].Y_beg]
        for el in self.mesh:
            x_def.append(el.X_end_curved)
            y_def.append(el.Y_end_curved)
        # Auto-title
        if title is None:
            title = "Cantilever Deflection"
        if iter_num is not None:
            title += f" | iter {iter_num}"
        if delta_tip is not None:
            title += f" | Δtip = {delta_tip:.2e} m"
        plt.figure(figsize=(10, 3))
        plt.plot(x_def, y_def, 'b-', linewidth=2.5, label='Deflected (Curved)')
        plt.plot([0, self.length_current], [0, 0], 'k--', alpha=0.6, linewidth=1, label='Undeformed')
        plt.xlim(0, self.length_current)
        plt.ylim(-0.1, 0.1) # Fixed Y bounds as requested
        plt.xlabel('X Position [m]')
        plt.ylabel('Y Deflection [m]')
        plt.title(title)
        plt.grid(True, alpha=0.3)
        plt.legend()
        plt.gca().set_aspect(1.0, adjustable='box')
        plt.tight_layout()
        if show:
            plt.show()

    def plot_deflection_and_stress(self, title=None, iter_num=None, delta_tip=None, show=True):
        """
        Plot the current deflected shape of the cantilever beam with superimposed stress observed.
        Parameters
        ----------
        title : str, optional
            Custom title. If None, auto-generated.
        iter_num : int, optional
            Current iteration number (for animation/debug).
        delta_tip : float, optional
            Tip displacement change (for convergence display).
        show : bool, default True
            Call plt.show() at the end (set False for subplots or animation).
        """
        # Collect deflected shape
        x_def = [self.mesh[0].X_beg]
        y_def = [self.mesh[0].Y_beg]
        for el in self.mesh:
            x_def.append(el.X_end_curved)
            y_def.append(el.Y_end_curved)
        # Collect stresses
        stresses = [el.stress_observed for el in self.mesh]
        # Prepare x and y for stress plot (constant per element)
        x_stress = []
        y_stress = []
        for i, stress in enumerate(stresses):
            start = i * self.mesh[0].L
            end = (i + 1) * self.mesh[0].L
            x_stress.extend([start, end])
            y_stress.extend([stress, stress])
        # Auto-title
        if title is None:
            title = "Cantilever Deflection and Stress"
        if iter_num is not None:
            title += f" | iter {iter_num}"
        if delta_tip is not None:
            title += f" | Δtip = {delta_tip:.2e} m"
        plt.figure(figsize=(10, 3))
        ax1 = plt.gca()
        ax1.plot(x_def, y_def, 'b-', linewidth=2.5, label='Deflected (Curved)')
        ax1.plot([0, self.length_current], [0, 0], 'k--', alpha=0.6, linewidth=1, label='Undeformed')
        ax1.set_xlim(0, self.length_current)
        ax1.set_ylim(-0.1, 0.1)  # Fixed Y bounds as requested
        ax1.set_xlabel('X Position [m]')
        ax1.set_ylabel('Y Deflection [m]')
        ax1.set_title(title)
        ax1.grid(True, alpha=0.3)
        ax1.set_aspect(1.0, adjustable='box')
        # Add stress on right axis
        ax2 = ax1.twinx()
        ax2.plot(x_stress, y_stress, 'r-', label='Stress Observed')
        ax2.set_ylabel('Stress Observed')
        # Combined legend
        handles1, labels1 = ax1.get_legend_handles_labels()
        handles2, labels2 = ax2.get_legend_handles_labels()
        ax1.legend(handles1 + handles2, labels1 + labels2)
        plt.tight_layout()
        if show:
            plt.show()



    def solve_targetless_dconv(self, max_iter = None):
        # iterates statics() and deflections() until geometric convergence is achieved

        converged = False
        X_tip_prev = self.mesh[-1].X_end_curved
        Y_tip_prev = self.mesh[-1].Y_end_curved

        curr_iter = 0 
        while not converged:


            if curr_iter > 0:
                X_tip_prev = X_tip_curr
                Y_tip_prev = Y_tip_curr
            self.statics()
            self.deflections()
            X_tip_curr = self.mesh[-1].X_end_curved
            Y_tip_curr = self.mesh[-1].Y_end_curved

            euclidean_distance = math.hypot(X_tip_curr - X_tip_prev, Y_tip_curr - Y_tip_prev)

            curr_iter += 1
            print("current iteration:" + str(curr_iter) + "\t\t tip deflection delta:" + str(euclidean_distance))

            if euclidean_distance < self.d_geometric_convergence:
                converged = True
                print("converged with tip deflection delta < " + str(self.d_geometric_convergence))
                #debug visualizer
                #self.plot_deflection()

            if max_iter != None and curr_iter > max_iter:
                print("failed to converge, reached max iteration limit")
                print("current iteration:" + str(curr_iter))

    def solve_targeted_dthconv(self, max_iter_target = None, max_iter_geometricfluctuation = None):
        #   implements a proportional controller for F and M iteration
        #   
        #   assert self.X_targets self.Y_targets self.theta_targets are not empty
        #
        #   for target in targets:
        #       while tip deflections have not setted yet
        #           iterates statics() and deflections() until geometric convergence/settlement is achieved for any one F-M input
        #           after convergence, assess d_tip and theta_tip offsets from target
        #
        #           if target convergence TRUE
        #               take snapshot of interal moments, stresses, and positions of beam elements
        #               tip deflection bool TRUE (breaks inner loop)
        #               increment target index
        #               
        #           else (not converged)
        #               increment F and M in direction to correct target offsets
        #               increment loop counter
        #               loop

        lens = [len(self.X_targets), len(self.Y_targets), len(self.theta_targets)]
        if not all(l == lens[0] for l in lens):
            raise ValueError("All target lists must have the same length")

        num_targets = len(self.X_targets)
        if num_targets == 0:
            raise ValueError("Target lists must not be empty")

        # OUTER LOOP: convergence to target position and angle by adjusting F and M
        for i in range(num_targets):
            converged_target = False
            target_iter = 0


            # INNER LOOP: geometric convergence for current loads (settles tip deflection fluctuations, similar to targetless solver)
            while not converged_target:
                #self.plot_deflection()
                converged_geometryfluctuations = False
                X_tip_prev = self.mesh[-1].X_end_curved
                Y_tip_prev = self.mesh[-1].Y_end_curved
                geometric_iter = 0
                while not converged_geometryfluctuations:
                    #=====DEBUG======
                    #if geometric_iter % 100 == 0:
                    #    self.plot_deflection()
                    #=====DEBUG======

                    if geometric_iter > 0:
                        X_tip_prev = X_tip_curr
                        Y_tip_prev = Y_tip_curr
                    self.statics()
                    self.deflections()
                    X_tip_curr = self.mesh[-1].X_end_curved
                    Y_tip_curr = self.mesh[-1].Y_end_curved
                    euclidean_distance = math.hypot(X_tip_curr - X_tip_prev, Y_tip_curr - Y_tip_prev)
                    if euclidean_distance < self.d_geometric_convergence:
                        converged_geometryfluctuations = True
                    geometric_iter += 1
                    if max_iter_geometricfluctuation is not None and geometric_iter > max_iter_geometricfluctuation:
                        print("failed to converge geometric fluctuations, reached max iteration limit")
                        print("current geometric iteration:" + str(geometric_iter))
                        break

                # GEOMETRIC CONVERGENCE ACHIEVED
                #print("geometric convergence achieved at iteration: " + str(geometric_iter))

                # now assess convergence to target
                theta_tip = self.mesh[-1].theta + self.mesh[-1].dtheta
                pos_converged = math.hypot(X_tip_curr - self.X_targets[i], Y_tip_curr - self.Y_targets[i]) <= self.d_target_convergence
                theta_converged = abs(theta_tip - self.theta_targets[i]) < self.theta_target_convergence
                #======DEBUG======
                #theta_converged = abs(theta_tip - self.theta_targets[i]) <= self.theta_target_convergenceprint(str(pos_converged) + " " + str(theta_converged))
                #print("minus " + str(abs(theta_tip-self.theta_targets[i])))
                #print("baseline " + str(self.theta_target_convergence))
                #print("bool  " + str(abs(theta_tip-self.theta_targets[i]) < self.theta_target_convergence))
                #======DEBUG======

                if pos_converged and theta_converged:
                    converged_target = True
                    print("converged ON TARGET " + str(i) + " with tip offset < " + str(self.d_target_convergence) + " m")
                    print("and angular offset < " + str(self.theta_target_convergence) + " rad")
                    # take snapshot of internal moments, stresses, and positions of beam elements
                    print("F_mag: " + str(self.F_magnitudes[-1]) + " N")
                    print("F_ang: " + str(self.F_angles[-1]) + " rad")
                    print("M: " + str(self.Ms[-1]) + " Nm")
                    self.plot_deflection()
                else:
                    # increment F and M in direction to correct target offsets
                    #=====DEBUG======TODO TODO TODO TODO TODO TODO TODO TODO TODO
                    if target_iter % 1000 == 0:
                        self.plot_deflection()
                    #=====DEBUG======

                    X_error = X_tip_curr - self.X_targets[i]
                    Y_error = Y_tip_curr - self.Y_targets[i]

                    delta_Fx = -self.Kp_F_magnitude * X_error # if target is to left of tip, X_error is +
                    delta_Fy = -self.Kp_F_magnitude * Y_error # if target is to below   tip, Y_error is +

                    current_Fx = self.F_magnitudes[-1] * math.cos(self.F_angles[-1])
                    current_Fy = self.F_magnitudes[-1] * math.sin(self.F_angles[-1])

                    new_Fx = current_Fx + delta_Fx
                    new_Fy = current_Fy + delta_Fy

                    self.F_magnitudes[-1] = math.sqrt(new_Fx ** 2 + new_Fy ** 2)
                    self.F_angles[-1] = math.atan2(new_Fy, new_Fx)

                    #TODO TODO TODO TODO TODO TODO TODO TODO TODO TODO
                    if(pos_converged):
                        self.Ms[-1] += self.Kp_M * (self.theta_targets[i] - theta_tip)  # Moment the tip to the correct heading
                    #if(pos_converged):
                    #    if (self.Ms[-1] + self.Kp_M * (self.theta_targets[i] - theta_tip) >= 0):  #Moment the tip to the correct heading
                    #        self.Ms[-1] += self.Kp_M * (self.theta_targets[i] - theta_tip)   #Moment the tip to the correct heading

                #print("current target-" + str(i) + "-seeking iteration:" + str(target_iter) + "\tF:" + str(self.F_magnitudes[-1]) + "\ta:" + str(self.F_angles[-1]) + "\tM:" + str(self.Ms[-1]))
                if target_iter % 100 == 0:
                    print(f"current target-{i}-seeking iteration:{target_iter}\tF:{self.F_magnitudes[-1]:.2e}\ta:{self.F_angles[-1]:.2e}\tM:{self.Ms[-1]:.2e}")
                target_iter += 1
                if max_iter_target is not None and target_iter > max_iter_target:
                    print("failed to converge, reached max iteration limit")
                    print("current iteration:" + str(target_iter))
                    break




# WORKFLOW
#   define construction blocks (beam parameter sets)
#   "CAD" the beam piecewise using ^^^ blocks
#   define loads
#   define convergence criteria and solver params
#   solve/iterate until convergence or failure
#       mission profile loop
#           while not converged on current target
#               statics()  
#               deflections()
#               assess convergence state
#           if enforcing fix-fix
#               update target
#               iterate_load()
#   save beam state
#   display metrics

if __name__ == "__main__":
    # Define constants
    E = 1.2e11      # E_ref, of Cu
    I_a = 9.79e-18    # Second moment of area [m^4] of standard flex ribbon
    I_b = 2.72e-16    # Second moment of area [m^4] of reinforced flex ribbon (additional 0.1mm PI tape on top)
    y_observe_a = -6.84e-6
    y_observe_b = -2.26e-5
    E_observe = E

    d_geo_conv      = 0.001     # [m]
    theta_geo_conv  = 0.01       # [rad]
    d_tar_conv      = 0.0001     # [m]
    theta_tar_conv  = 0.01#0.05       # [rad]
    Kp_F_angle      = 0.1      # [rad/rad]
    Kp_F_magnitude  = 1e-4      # [N/m]
    Kp_M            = 1e-8      # [Nm/rad]

    model = Model(d_geo_conv, theta_geo_conv, d_tar_conv, theta_tar_conv, Kp_F_magnitude, Kp_F_angle, Kp_M)


    if(1):
        model.append_beam(E=E, I=I_b, L_segment=0.01, L_element=0.001, y_observe=y_observe_a, E_observe=E_observe)
        model.append_beam(E=E, I=I_a, L_segment=0.09, L_element=0.001, y_observe=y_observe_a, E_observe=E_observe)
        #model.apply_downward_tip_force(0.0008)
        #model.F_magnitudes[-1] = 0.0007
        #model.F_angles[-1] = math.pi/2
        model.apply_tip_moment(-0.00003)
        model.solve_targetless_dconv()
        print("X_tip \t\t" + str(model.mesh[-1].X_end_curved))
        print("Y_tip \t\t" + str(model.mesh[-1].Y_end_curved))
        print("theta tip \t" + str(model.mesh[-1].theta + model.mesh[-1].dtheta))
        #model.solve_targeted_dthconv()
        #model.plot_deflection_and_stress()
        model.plot_deflection()
    else:
        model.append_beam(E=E, I=I_a, L_segment=0.1, L_element=0.001,
                          y_observe=y_observe_a, E_observe=E_observe)
        model.apply_downward_tip_force(0.0000001)
        #model.apply_tip_moment(0.000001)
#        model.X_targets = [
#            0.09755283, 0.09648882, 0.09524135, 0.09381533, 0.0922164,
#            0.09045085, 0.08852566, 0.08644843, 0.08422736, 0.0818712,
#            0.07938926, 0.07679134, 0.07408768, 0.07128896, 0.06840623,
#            0.06545085
#        ]
#
#        model.Y_targets = [
#            -0.01545, -0.01841, -0.02129, -0.02409, -0.02679,
#            -0.02939, -0.03187, -0.03423, -0.03645, -0.03853,
#            -0.04045, -0.04222, -0.04382, -0.04524, -0.04649,
#            -0.04755
#        ]
#
#        model.theta_targets = [
#            -0.31416, -0.37699, -0.43982, -0.50265, -0.56549,
#            -0.62832, -0.69115, -0.75398, -0.81681, -0.87965,
#            -0.94248, -1.00531, -1.06814, -1.13097, -1.19381,
#            -1.25664
#        ]
        model.X_targets = [
            0.1, 0.09990134, 0.09960574, 0.09911436, 0.09842916,
            0.09755283, 0.09648882, 0.09524135, 0.09381533, 0.0922164,
            0.09045085, 0.08852566, 0.08644843, 0.08422736, 0.0818712,
            0.07938926, 0.07679134, 0.07408768, 0.07128896, 0.06840623,
            0.06545085
        ]

        model.Y_targets = [
            0.0, -0.00314, -0.00627, -0.00937, -0.01243,
            -0.01545, -0.01841, -0.02129, -0.02409, -0.02679,
            -0.02939, -0.03187, -0.03423, -0.03645, -0.03853,
            -0.04045, -0.04222, -0.04382, -0.04524, -0.04649,
            -0.04755
        ]

        model.theta_targets = [
            0.0, -0.06283, -0.12566, -0.1885, -0.25133,
            -0.31416, -0.37699, -0.43982, -0.50265, -0.56549,
            -0.62832, -0.69115, -0.75398, -0.81681, -0.87965,
            -0.94248, -1.00531, -1.06814, -1.13097, -1.19381,
            -1.25664
        ]

        model.solve_targeted_dthconv()
