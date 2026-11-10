# Verily - A algebraically-derived finite element framework in Python
# Copyright (C) 2026  Jalani Ziad Eanochs
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Affero General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Affero General Public License for more details.
#
# You should have received a copy of the GNU Affero General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.


""" 
Solver Routines

"""

import element_objects as eobj
import quadrature_routines as qud
import mesh_object as mobj
import numpy as np

from enum import Enum, auto
from dataclasses import dataclass
from collections.abc import Callable

# Boundary Condition Defintion
class BC_Types(Enum):
    Dirichlet = auto()
    Neumann = auto()
    Robin = auto()

@dataclass
class BC_Definition:
    region_name: str
    bc_type: BC_Types
    func_obj: Callable[[float, float], float]
    alpha_func: Callable[[float, float], float]
    beta_func: Callable[[float, float], float]

def create_bc_dirichlet(region_name: str, objective_func: Callable[[float, float], float]) -> BC_Definition:
    a_func = lambda x, y: 1
    b_func = lambda x, y: 0

    return BC_Definition(region_name, BC_Types.Dirichlet, objective_func, a_func, b_func)

def create_bc_neumann(region_name: str, gradient_func: Callable[[float, float], float]) -> BC_Definition:
    a_func = lambda x, y: 0
    b_func = lambda x, y: 1
    
    return BC_Definition(region_name, BC_Types.Neumann, gradient_func, a_func, b_func)

def create_bc_robin(region_name: str, gradient_func: Callable[[float, float], float], alpha_func: Callable[[float, float], float], beta_func: Callable[[float, float], float]) -> BC_Definition:
    return BC_Definition(region_name, BC_Types.Robin, gradient_func, alpha_func, beta_func)
    


class Poisson_Solver:
    def __init__(self, mesh_obj: mobj.Mesh2D, bc_list: list[BC_Definition], driving_func: Callable[[float, float], float], integration_order: int):
        self.mesh_obj = mesh_obj
        self.bc_list = bc_list
        self.driving_func = driving_func
        
        if (integration_order > 5): raise Exception("Order must be 5 or less.")
        self.order = integration_order

    @staticmethod
    def integrand_K_ij(element_2d, eval_point: tuple[float, float], i, j):
        jac_inv = np.linalg.inv(element_2d.jac(*eval_point))
        # Calculate the physical i-th shape function gradient
        shape_i = jac_inv@element_2d.shp_grad(i, *eval_point)
        shape_j = jac_inv@element_2d.shp_grad(j, *eval_point)
        
        result = shape_i.T@shape_j
    
        return result[0, 0]

    @staticmethod    
    def integrand_F_i(element_2d, eval_point: tuple[float, float], i, driving_func):
        x_phy = element_2d.iso_to_phys(*eval_point)[0]
        y_phy = element_2d.iso_to_phys(*eval_point)[1]
        
        result = element_2d.shp_func(i, *eval_point)*driving_func(x_phy, y_phy)

        """
        print("Shape Function", i, "=", element_2d.shp_func(i, *eval_point))
        print("eval point", "x1", eval_point[0], "x2", eval_point[1])
        print("eval point physical", "x1", x_phy, "x2", y_phy)
        print("Function Evaluation at physical points:", driving_func(x_phy, y_phy))
        """
    
        return result

    @staticmethod   
    def integrand_K_ij_bound(element_1d, eval_point: float, i, j, alpha, beta):
        shp_i = element_1d.shp_func(i, eval_point)
        shp_j = element_1d.shp_func(j, eval_point)

        phy_point = element_1d.iso_to_phys(eval_point)
        alpha_point = alpha(phy_point[0], phy_point[1])
        beta_point = beta(phy_point[0], phy_point[1])
    
        result = (alpha_point/beta_point)*shp_i*shp_j
    
        return result

    @staticmethod    
    def integrand_F_i_bound(element_1d, eval_point: float, i, beta, gradient_func):
        phy_point = element_1d.iso_to_phys(eval_point)
        beta_point = beta(phy_point[0], phy_point[1])

        result = (gradient_func(phy_point[0], phy_point[1])*element_1d.shp_func(i, eval_point))/beta_point
    
        return result

    @staticmethod    
    def K_ij_local(element, integration_order):
        # Get number of nodes
        K_local = np.zeros((len(element.nodes), len(element.nodes)))
        for i in range(len(element.nodes)):
            for j in range(len(element.nodes)):
                # Pre-load the integrand functions here
                integrand = lambda point: Poisson_Solver.integrand_K_ij(element, point, i, j)
                tria_ele_bool = (type(element) == eobj.Linear_Tria_Element) or (type(element) == eobj.Quadratic_Tria_Element) or (type(element) == eobj.Cubic_Tria_Element)
                quad_ele_bool = (type(element) == eobj.Linear_Quad_Element) or (type(element) == eobj.Quadratic_Quad_Element) or (type(element) == eobj.Cubic_Quad_Element)
    
                if (tria_ele_bool): K_local[i, j] += qud.quad_triangular(integrand, element, integration_order)
                elif (quad_ele_bool): K_local[i, j] += qud.quad_rectilinear_2D(integrand, element, integration_order)
                else: raise Exception("Wrong element type.")
    
        return K_local

    @staticmethod
    def F_i_local(element, driving_func, integration_order):
        # Get number of nodes
        F_local = np.zeros((len(element.nodes), 1))
        for i in range(len(element.nodes)):
            # Pre-load the integrand functions here
            integrand = lambda point: Poisson_Solver.integrand_F_i(element, point, i, driving_func)
            tria_ele_bool = (type(element) == eobj.Linear_Tria_Element) or (type(element) == eobj.Quadratic_Tria_Element) or (type(element) == eobj.Cubic_Tria_Element)
            quad_ele_bool = (type(element) == eobj.Linear_Quad_Element) or (type(element) == eobj.Quadratic_Quad_Element) or (type(element) == eobj.Cubic_Quad_Element)
    
            if (tria_ele_bool): F_local[i, 0] += qud.quad_triangular(integrand, element, integration_order)
            elif (quad_ele_bool): F_local[i, 0] += qud.quad_rectilinear_2D(integrand, element, integration_order)
            else: raise Exception("Wrong element type.")
    
        return F_local

    @staticmethod            
    def K_ij_boundary_local(element, alpha, beta, integration_order):
        # Get number of nodes
        K_local = np.zeros((len(element.nodes), len(element.nodes)))
        for i in range(len(element.nodes)):
            for j in range(len(element.nodes)):
                # Pre-load the integrand functions here
                integrand = lambda point: Poisson_Solver.integrand_K_ij_bound(element, point, i, j, alpha, beta)
                line_ele_bool = (type(element) == eobj.Linear_Line_Element) or (type(element) == eobj.Quadratic_Line_Element) or (type(element) == eobj.Cubic_Line_Element)
    
                if (line_ele_bool): K_local[i, j] += qud.quad_rectilinear_1D(integrand, element, integration_order)
                else: raise Exception("Wrong element type.")
    
        return K_local

    @staticmethod            
    def F_i_boundary_local(element, gradient_normal: Callable[[float, float], float], beta, integration_order):
        # Get number of nodes
        F_local = np.zeros((len(element.nodes), 1))
        for i in range(len(element.nodes)):
            # Pre-load the integrand functions here
            integrand = lambda point: Poisson_Solver.integrand_F_i_bound(element, point, i, beta, gradient_normal)
            line_ele_bool = (type(element) == eobj.Linear_Line_Element) or (type(element) == eobj.Quadratic_Line_Element) or (type(element) == eobj.Cubic_Line_Element)
    
            if (line_ele_bool): F_local[i, 0] = qud.quad_rectilinear_1D(integrand, element, integration_order)
            else: raise Exception("Wrong element type.")
    
        return F_local

    def solve(self, introspection = False):
        # Helper function
        def pull_element_by_index(index):
            start = self.mesh_obj.node_offset[index]
            end = self.mesh_obj.node_offset[index + 1]
        
            return self.mesh_obj.node_connectivity[start:end]

            
        # If introspection is allowed, print out the node connectivity and offset
        if introspection:
            print("Element connectivity chart")
            print(self.mesh_obj.node_connectivity)
            print(self.mesh_obj.node_offset)
            print()
        
        # Allocate the global matrices
        num_nodes = self.mesh_obj.num_nodes
        K_global = np.zeros((num_nodes, num_nodes))
        F_global = np.zeros((num_nodes, 1))
        
        for i, ele in enumerate(self.mesh_obj.element_list):
            if type(ele) == eobj.Linear_Line_Element: continue # Skip the boundary element types
            K_current = Poisson_Solver.K_ij_local(ele, self.order)
            F_current = Poisson_Solver.F_i_local(ele, self.driving_func, self.order)

            if introspection:
                print(f"Element {i} assembly")
                print(K_current)
                print(F_current)
                print()

            conn_list = pull_element_by_index(i)

            for j in range(len(ele.nodes)):
                F_global[conn_list[j], 0] += F_current[j, 0]
                for k in range(len(ele.nodes)):
                    K_global[conn_list[j], conn_list[k]] += K_current[j, k]
        
        # Negate the F-vector according to the discretization
        #F_global *= -1 #Removed for now due the negative Laplacian being used

        # If introspection is allowed, print the matrices at this point
        if introspection:
            print("Before application of boundary conditions")
            print(K_global)
            print(F_global)
            print()

        # Boundary Condition Application Section
        # Branch off to helper functions from here
        dirichlet_region_list = []
        for bc_def in self.bc_list:
            match bc_def.bc_type:
                case BC_Types.Dirichlet:
                    # Come back to this later; Dirichlet BCs directly alter the matrix
                    dirichlet_region_list.append(bc_def)
                    continue
                case BC_Types.Neumann:
                    # Iterate through the boundary elements of the matching region
                    for ele_bound_id in self.mesh_obj.boundary_elements[bc_def.region_name]:
                        bound_ele = self.mesh_obj.element_list[ele_bound_id]
                        conn_list = self.mesh_obj.get_ele_conn(ele_bound_id)

                        F_bound = Poisson_Solver.F_i_boundary_local(bound_ele, bc_def.func_obj, bc_def.beta_func, self.order)

                        if introspection:
                            print(f"Boundary Element {ele_bound_id}, Neumann")
                            print(F_bound)
                            print()

                        for i in range(len(bound_ele.nodes)): 
                            F_global[conn_list[i], 0] += F_bound[i, 0]
                    
                case BC_Types.Robin:
                    # Iterate through the boundary elements of the matching region
                    for ele_bound_id in self.mesh_obj.boundary_elements[bc_def.region_name]:
                        bound_ele = self.mesh_obj.element_list[ele_bound_id]
                        conn_list = self.mesh_obj.get_ele_conn(ele_bound_id)

                        F_bound = Poisson_Solver.F_i_boundary_local(bound_ele, bc_def.func_obj, bc_def.beta_func, self.order)
                        K_bound = Poisson_Solver.K_ij_boundary_local(bound_ele, bc_def.alpha_func, bc_def.beta_func, self.order)

                        if introspection:
                            print(f"Boundary Element {ele_bound_id}, Robin")
                            print(K_bound)
                            print(F_bound)
                            print()

                        for j in range(len(bound_ele.nodes)):
                            F_global[conn_list[j], 0] += F_bound[j, 0]
                            for k in range(len(bound_ele.nodes)):
                                K_global[conn_list[j], conn_list[k]] += K_bound[j, k]
                    
                case _:
                    raise Exception("Completely unknown BC type.")
       
        if introspection:
            print("Before application of Dirichlet BCs, after application of Robin and Neumann BCs")
            print(K_global)
            print(F_global)
            print()

        # Dirichlet BC Section
        # First, iterate and apply the Dirichlet BCs
        for bc_def in dirichlet_region_list:
            # Go through each of the nodes in the selected region, compute the Dirichlet based upon poistion, then directly alter the matrix
            for node_id in self.mesh_obj.boundary_nodes[bc_def.region_name]:
                node_coor = self.mesh_obj.get_node_coor_by_index(node_id)
                essential_value = bc_def.func_obj(node_coor[0], node_coor[1])

                if introspection:
                    print(f"Node {node_id}, Dirichlet")
                    print(f"Node coordinate {node_coor}: Calculated Boundary Value: {essential_value}")
                    print()

                # Get the i-th (i = node_id) column from the global matrix, multiply it by the Dirichlet value, then subtract this vector from the global constant matrix
                known_contrib = (K_global[:, node_id]*essential_value).reshape(-1, 1)
                F_global -= known_contrib

                F_global[node_id, 0] = essential_value
                K_global[node_id, :] = 0
                K_global[:, node_id] = 0
                K_global[node_id, node_id] = 1

        # If introspection is allowed, print the matrices at this point
        if introspection:
            print("After application of boundary conditions")
            print(K_global)
            print(F_global)
            print()


        # Solve.
        variable_matrix = np.linalg.inv(K_global)@F_global

        return variable_matrix
        
            
    
