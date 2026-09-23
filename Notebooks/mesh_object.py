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
Mesh Object and Utilities

"""

import numpy as np
import element_objects as eobj
import matplotlib.pyplot as plt

from dataclasses import dataclass


@dataclass
class Mesh2D:
    x_coor_points: np.ndarray
    y_coor_points: np.ndarray
    element_list: list # TODO: Change to proper element types
    boundary_nodes: dict[str, list]
    boundary_elements: dict[str, list[int]]
    node_connectivity: int
    node_offset: int
    num_nodes: int
    num_elements: int

    def get_ele_conn(self, index):
        start = self.node_offset[index]
        end = self.node_offset[index + 1]
    
        return self.node_connectivity[start:end]

    def get_node_coor_by_index(self, index):
        # Flatten the x and y coordinates points
        x_flat = self.x_coor_points.flatten()
        y_flat = self.y_coor_points.flatten()

        return np.array([x_flat[index], y_flat[index]])

    def evaluate_sol_at_point(self, x, y, sol_field):
        # Ensure that the solution field matches the number of nodes
        sol_field_flat = sol_field.flatten()
        assert self.num_nodes == len(sol_field_flat)

        for i, ele in enumerate(self.element_list):
            # Calculate the first and second triagular coordinates
            tria_coor1 = ele.N0_phy(x, y)
            tria_coor2 = ele.N1_phy(x, y)
            tria_coor3 = ele.N2_phy(x, y)

            # Ensure the result is equal to 1
            barycentric_sum = tria_coor1 + tria_coor2 + tria_coor3
            
            if tria_coor1 >= 0 and tria_coor2 >= 0 and tria_coor3 >= 0:
                # The point is in the selected triangular element; evaluate with the computed barycetric coordinates and the associated solution points
                # Get the connectivity chart
                node_conn = self.get_ele_conn(i)
                solution_sum = 0
                for n, tria_coor in zip(node_conn, [tria_coor1, tria_coor2, tria_coor3]):
                    solution_sum += sol_field[n]*tria_coor

                return solution_sum

        # If the loop is exited, this means that no element contained the selected point; return an error
        raise Exception(f"The point ({x}, {y}) was not within the bounds of the mesh.")
                    

    def _plot_tria(self, tria_ele, ele_index, ax_obj, color, alpha_t, show_elem_num):
        # Plot lines
        ax_obj.plot([tria_ele.nodes[0].x, tria_ele.nodes[1].x], [tria_ele.nodes[0].y, tria_ele.nodes[1].y], color = color, alpha = alpha_t)
        ax_obj.plot([tria_ele.nodes[1].x, tria_ele.nodes[2].x], [tria_ele.nodes[1].y, tria_ele.nodes[2].y], color = color, alpha = alpha_t)
        ax_obj.plot([tria_ele.nodes[2].x, tria_ele.nodes[0].x], [tria_ele.nodes[2].y, tria_ele.nodes[0].y], color = color, alpha = alpha_t)

        # Calculate the centroid location to place the element index at
        if show_elem_num:
            x_sum = sum(tria_ele.nodes[idx].x for idx in range(3))
            y_sum = sum(tria_ele.nodes[idx].y for idx in range(3))
    
            ax_obj.text(x_sum/3, y_sum/3, ele_index, color = "b")


    def plot_mesh(self, ax_obj, indices: bool, alpha_nodes = 0.3, alpha_tria = 0.3):
        ax_obj.grid()

        # Plot the points on the graph first
        ax_obj.scatter(self.x_coor_points, self.y_coor_points, alpha=alpha_nodes)
        node_coords = [(x, y) for x, y in zip(self.x_coor_points.flatten(), self.y_coor_points.flatten())]

        # Plot the node indices here
        for i, nde in enumerate(node_coords):
            ax_obj.text(nde[0] + 0.002, nde[1] - 0.002, i, color = "g")
            
        for i, ele in enumerate(self.element_list):
            color = "r" if i%2 == 0 else "b"
            if type(ele) != eobj.Linear_Tria_Element: continue
            self._plot_tria(ele, i, ax_obj, color, alpha_tria, indices)

        ax_obj.invert_yaxis()
            


# Maim Mesh creation routine
def create_rect_mesh(length = 1, h = 0.1, order = 1, ele_type = "tria") -> Mesh2D:
    num = int(length/h) + 1 # Add by 1 to include endpoints
    coor_points = np.linspace(0, length, num)

    # Create the grid of points
    X, Y = np.meshgrid(coor_points, coor_points)

    # Create the global node index grid, 1 is at the top left of the mesh
    global_node_indices = np.arange(0, num**2).reshape(num, num)

    # Generate the directional dictionary of boundary nodes
    boundary_node_dict = {
        "Bottom": list(global_node_indices[0, :]),
        "Left": list(global_node_indices[:, 0]),
        "Top": list(global_node_indices[-1, :]),
        "Right": list(global_node_indices[:, -1])
    }


    # Establish the element lists and the node connectivity and offset lists
    element_list = []
    node_connectivity = []
    node_offsets = [0]

    # Iterate through a square segment of the mesh
    # For each square, either a quadrilaterial element or two triangular elements are created (depending on the option)
    number_of_elements = 0
    for row in range(1, num):
        # The number of rows to be gotten are dependant upon the order
        # Get two rows for linear, 3 rows for quadratic
        # TODO: Need to implement this
        node_index_slice = global_node_indices[row - 1:row + 1, :]
        X_slice = X[row - 1:row + 1, :]
        Y_slice = Y[row - 1:row + 1, :]

        # Iterate through the rows to get a square of values
        for col in range(1, num):
            node_index_square = node_index_slice[:2, col - 1:col + 1]
            X_square = X_slice[:2, col - 1:col + 1]
            Y_square = Y_slice[:2, col - 1:col + 1]

            # Iterate through the list and create the elements
            # Take the nodes and either produce a quad element or two tria elements
            if ele_type == "tria":
                # Lower right (bottom) tria
                #            BVc
                #           / |
                #          /  |
                #         /   |
                #        /    |
                #       /     |
                #      /      |
                #     /       |
                #    /        |
                #   /         |
                #  BVa-------BVb
                BVa = eobj.Node(X_square[1, 0], Y_square[1, 0], 0)
                BVb = eobj.Node(X_square[1, 1], Y_square[1, 1], 0)
                BVc = eobj.Node(X_square[0, 1], Y_square[0, 1], 0)
                BVa_index = node_index_square[1, 0]
                BVb_index = node_index_square[1, 1]
                BVc_index = node_index_square[0, 1]
                bottom_indices = [BVa_index, BVb_index, BVc_index]

                # Upper left (top) tria
                # TVb--------TVa
                #   |         /
                #   |        /  
                #   |       /   
                #   |      /    
                #   |     /     
                #   |    / 
                #   |   /
                #   |  /
                #   | /
                #  TVc
                TVa = eobj.Node(X_square[0, 1], Y_square[0, 1], 0)
                TVb = eobj.Node(X_square[0, 0], Y_square[0, 0], 0)
                TVc = eobj.Node(X_square[1, 0], Y_square[1, 0], 0)
                TVa_index = node_index_square[0, 1]
                TVb_index = node_index_square[0, 0]
                TVc_index = node_index_square[1, 0]
                top_indices = [TVa_index, TVb_index, TVc_index]

                # Create elements, push them into the list
                # Same with the node connectivity and offset list
                e1_bottom = eobj.Linear_Tria_Element(BVa, BVb, BVc)
                e2_top = eobj.Linear_Tria_Element(TVa, TVb, TVc)
                element_list.extend([e1_bottom, e2_top])
                number_of_elements += 2

                # Add the offset by using the last length and adding the length of the current index list
                node_offsets.append(node_offsets[-1] + len(bottom_indices))
                node_offsets.append(node_offsets[-1] + len(top_indices))

                # Extend the connectivity list
                node_connectivity.extend(bottom_indices)
                node_connectivity.extend(top_indices)
            
            elif ele_type == "quad":
                pass

    # Now, generate the boundary line elements
    boundary_ele_dict = {}
    for region, node_list in boundary_node_dict.items():
        ele_list = []
        for i in range(1, len(node_list)):
            # Find the coordinates by flatting the X and Y meshgrid arrays, then simply indexing
            X_flat = X.flatten()
            Y_flat = Y.flatten()

            c1 = eobj.Node(X_flat[node_list[i - 1]], Y_flat[node_list[i - 1]], 0)
            c2 = eobj.Node(X_flat[node_list[i]], Y_flat[node_list[i]], 0)

            # This ensures that the vector direction goes counter-clockwise around the boundary
            if region == "Bottom" or region == "Right":
                boundary_ele = eobj.Linear_Line_Element(c2, c1)
            else:
                boundary_ele = eobj.Linear_Line_Element(c1, c2)

            element_list.append(boundary_ele)

            # Update the node connectivity and offset lists
            if region == "Bottom" or region == "Right":
                node_connectivity.extend([node_list[i], node_list[i - 1]])
            else:
                node_connectivity.extend([node_list[i - 1], node_list[i]])
            node_offsets.append(node_offsets[-1] + 2)

            ele_list.append(len(element_list) - 1)

        boundary_ele_dict[region] = ele_list
    
    number_of_nodes = num**2

    # Create the mesher object
    return_mesh = Mesh2D(X, Y, element_list, boundary_node_dict, boundary_ele_dict, node_connectivity, node_offsets, number_of_nodes, number_of_elements)

    return return_mesh

# Function that 
