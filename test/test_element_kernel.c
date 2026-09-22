#include <stdlib.h>
#include <stdio.h>
#include <check.h>

#include "secondary.h"

#define TOL 1e-5

// Heap Allocated Elements
// Set up by setup functions, freed by teardowns
struct Sec_Element* line_linear = NULL;
struct Sec_Element* line_quadratic = NULL;
struct Sec_Element* line_cubic = NULL;

struct Sec_Element* tria_linear = NULL;
struct Sec_Element* tria_quadratic = NULL;
struct Sec_Element* tria_cubic = NULL;

struct Sec_Element* quad_linear = NULL;
struct Sec_Element* quad_quadratic = NULL;
struct Sec_Element* quad_cubic = NULL;

// Arrays of Isoparametric Points
// These are the points where the various functions will be tested
double line_ele_linear_points[2] = {-1, 1};
double line_ele_quadratic_points[3] = {-1, 1, 0};
double line_ele_cubic_points[4] = {-1, 1, -0.3333333, 0.33333333};

double tria_ele_linear_points[3][2] = { {1, 0}, {0, 1}, {0, 0} };
double tria_ele_quadratic_points[6][2] = { {1, 0}, {0, 1}, {0, 0}, {0.5, 0.5}, {0, 0.5}, {0.5, 0} };
double tria_ele_cubic_points[10][2] = { {1, 0}, {0, 1}, {0, 0}, {0.666667, 0.3333333}, {0.333333, 0.666667}, {0, 0.6666667}, {0, 0.3333333}, {0.3333333, 0}, {0.6666667, 0}, {0.33333333, 0.3333333} };

double quad_ele_linear_points[4][2] = { {-1, -1}, {1, -1}, {1, 1}, {-1, 1} };
double quad_ele_quadratic_points[9][2] = { {-1, -1}, {1, -1}, {1, 1}, {-1, 1}, {0, -1}, {1, 0}, {0, 1}, {-1, 0}, {0, 0} };
double quad_ele_cubic_points[16][2] = { {-1, -1}, {1, -1}, {1, 1}, {-1, 1}, {-0.3333333, -1}, {0.3333333, -1}, {1, -0.3333333}, {1, 0.3333333}, {0.3333333, 1}, {-0.3333333, 1}, {-1, 0.3333333}, {-1, -0.3333333}, {-0.3333333, -0.3333333}, {0.3333333, -0.3333333}, {0.3333333, 0.3333333}, {-0.3333333, 0.3333333} };

// Answer Arrays, Matrices, and Vectors
// Below are the answers for the various tests to pull upon.
// Note that the shape functions, given the isoparametric points, should all be equal to 1.

// Shape Function Gradients
double line_ele_linear_shp_grad[2] = {-0.5, 0.5};
double line_ele_quadratic_shp_grad[3] = {-1.5, 1.5, 0};
double line_ele_cubic_shp_grad[4] = {-2.75, 2.75, -0.75, 0.75};

double tria_ele_linear_shp_grad[3][2] = {
    {1, 0},
    {0, 1},
    {-1, -1}
};
double tria_ele_quadratic_shp_grad[6][2] = {
    {3, 0},
    {0, 3},
    {-3, -3},
    {2, 2},
    {-2, 0},
    {0, -2}
};
double tria_ele_cubic_shp_grad[10][2] = {
    {5.5, 0},
    {0, 5.5},
    {-5.5, -5.5},
    {4.5, 3},
    {3, 4.5},
    {-3, 1.5},
    {-4.5, -1.5},
    {-1.5, -4.5},
    {1.5, -3},
    {0, 0}
};

double quad_ele_linear_shp_grad[4][2] = {
    {-0.5, -0.5},
    {0.5, -0.5},
    {0.5, 0.5},
    {-0.5, 0.5}
};
double quad_ele_quadratic_shp_grad[9][2] = {
    {-1.5, -1.5},
    {1.5, -1.5},
    {1.5, 1.5},
    {-1.5, 1.5},
    {0, -1.5},
    {1.5, 0},
    {0, 1.5},
    {-1.5, 0},
    {0, 0}
};
double quad_ele_cubic_shp_grad[16][2] = {
    {-2.75, -2.75},
    {2.75, -2.75},
    {2.75, 2.75},
    {-2.75, 2.75},
    {-0.75, -2.75},
    {0.75, -2.75},
    {2.75, -0.75},
    {2.75, 0.75},
    {0.75, 2.75},
    {-0.75, 2.75},
    {-2.75, 0.75},
    {-2.75, -0.75},
    {-0.75, -0.75},
    {0.75, -0.75},
    {0.75, 0.75},
    {-0.75, 0.75}
};

// Jacobians
double line_ele_linear_jac[2] = {1.5, 1.5};
double line_ele_quadratic_jac[3] = {-0.5, 3.5, 1.5};
double line_ele_cubic_jac[4] = {-1.425, -0.975, 2.325, 2.475};

double tria_ele_linear_jac[3][4] = {
    {3.00000000000000, 0, 0, 2.00000000000000},
    {3.00000000000000, 0, 0, 2.00000000000000},
    {3.00000000000000, 0, 0, 2.00000000000000}
};
double tria_ele_quadratic_jac[6][4] = {
    {5.00000000000000, 0, 0.e-124, 2.00000000000000},
    {1.00000000000000, 0.e-124, 0, 2.00000000000000},
    {1.00000000000000, 0, 0, 2.00000000000000},
    {3.00000000000000, 0.e-125, 0.e-125, 2.00000000000000},
    {1.00000000000000, 0.e-125, 0, 2.00000000000000},
    {3.00000000000000, 0, 0.e-125, 2.00000000000000}
};
double tria_ele_cubic_jac[10][4] = {
    {-1.05000000000000, 0, 0.e-124, 2.00000000000000},
    {3.00000000000000, 0.e-124, 0, -6.55000000000000},
    {3.00000000000000, 0, 0, 2.00000000000000},
    {-1.20000000000000, -4.20000000000000, -4.20000000000000, 0.650000000000002},
    {0.150000000000002, -4.20000000000000, -4.20000000000000, -2.20000000000000},
    {7.20000000000000, 4.20000000000000, 0, 2.00000000000000},
    {7.20000000000000, 4.20000000000000, 0, 4.85000000000000},
    {4.35000000000000, 0, 4.20000000000000, 6.20000000000000},
    {3.00000000000000, 0, 4.20000000000000, 6.20000000000000},
    {4.35000000000000, 3.49720252756924e-16, 3.49720252756924e-16, 4.85000000000000}
};

double quad_ele_linear_jac[4][4] = {
    {2.00000000000000, 0.e-253, 0.e-253, 2.00000000000000},
    {2.00000000000000, 0.e-253, 0.e-125, 2.00000000000000},
    {2.00000000000000, 0.e-125, 0.e-125, 2.00000000000000},
    {2.00000000000000, 0.e-125, 0.e-253, 2.00000000000000}
};
double quad_ele_quadratic_jac[9][4] = {
    {2.00000000000000, 0.e-261, 0.e-261, 2.00000000000000},
    {2.00000000000000, -0.e-261, 0.e-124, 2.00000000000000},
    {2.00000000000000, 0.e-124, 0.e-124, 2.00000000000000},
    {2.00000000000000, 0.e-124, -0.e-261, 2.00000000000000},
    {2.00000000000000, 0.e-522, 0.e-124, 2.00000000000000},
    {2.00000000000000, 0.e-124, 0.e-125, 2.00000000000000},
    {2.00000000000000, 0.e-125, 0.e-124, 2.00000000000000},
    {2.00000000000000, 0.e-124, 0.e-522, 2.00000000000000},
    {2.00000000000000, 0.e-125, 0.e-125, 2.00000000000000}
};
double quad_ele_cubic_jac[16][4] = {
    {8.75000000000000, -5.85000000000000, 4.50000000000000, 6.50000000000000},
    {14.3750000000000, -11.7000000000000, -11.9250000000000, 7.85000000000000},
    {3.80000000000000, 13.5000000000000, 3.15000000000000, 13.9250000000000},
    {5.15000000000000, -0.e-597, -4.50000000000000, 6.50000000000000},
    {-2.12500000000000, 3.90000000000000, 1.37500000000000, 5.50000000000000},
    {-0.250000000000000, 1.95000000000000, 5.80000000000000, -2.65000000000000},
    {-5.50000000000000, -1.92500000000000, -1.05000000000000, -1.97500000000000},
    {-1.92500000000000, -5.50000000000000, 3.97500000000000, 0.0499999999999997},
    {0.950000000000000, -2.49800180540660e-16, 2.65000000000000, -5.80000000000000},
    {1.40000000000000, -4.50000000000000, 0.250000000000000, 1.00000000000000},
    {-0.350000000000000, -1.00000000000000, -1.50000000000000, 0.500000000000000},
    {-1.00000000000000, -0.350000000000000, 1.50000000000000, 0.500000000000000},
    {0.500000000000000, 0.175000000000000, 0.250000000000000, 1.00000000000000},
    {-1.00000000000000, -0.350000000000000, 0.850000000000000, 0.200000000000000},
    {-0.350000000000000, -1.00000000000000, -0.200000000000000, -0.850000000000000},
    {0.175000000000000, 0.500000000000000, -0.125000000000000, -0.500000000000000}
};


// Jacobian Inverses
double line_ele_linear_jac_inv[2] = {0.666667, 0.666667};
double line_ele_quadratic_jac_inv[3] = {-2.0, 0.28571428, 0.6666667};
double line_ele_cubic_jac_inv[4] = {-0.701754386, -1.02564102, 0.430107523, 0.404040404};

double tria_ele_linear_jac_inv[3][4] = {
    {0.3333333333333333, 0.0, 0.0, 0.5},
    {0.3333333333333333, 0.0, 0.0, 0.5},
    {0.3333333333333333, 0.0, 0.0, 0.5}
};
double tria_ele_quadratic_jac_inv[6][4] = {
    {0.2, 0.0, -9.454570104612594e-126, 0.5},
    {1.0, -4.727285052306297e-125, 0.0, 0.5},
    {1.0, 0.0, 0.0, 0.5},
    {0.3333333333333333, -7.878808420510494e-126, -7.878808420510494e-126, 0.5},
    {1.0, -2.3636425261531484e-125, 0.0, 0.5},
    {0.3333333333333333, 0.0, -7.878808420510494e-126, 0.5}
};
double tria_ele_cubic_jac_inv[10][4] = {
    {-0.9523809523809518, -0.0, 1.8008704961166833e-124, 0.5},
    {0.3333333333333333, 1.9245944233308074e-125, -0.0, -0.15267175572519082},
    {0.3333333333333333, 0.0, 0.0, 0.5},
    {-0.035287730727470254, -0.228013029315961, -0.22801302931596093, 0.0651465798045602},
    {0.122426265998887, -0.2337228714524207, -0.23372287145242077, -0.00834724540901512},
    {0.1388888888888889, -0.29166666666666663, 0.0, 0.4999999999999999},
    {0.1388888888888889, -0.12027491408934705, 0.0, 0.20618556701030927},
    {0.22988505747126434, 0.0, -0.15572858731924358, 0.16129032258064518},
    {0.3333333333333333, 0.0, -0.22580645161290322, 0.16129032258064516},
    {0.22988505747126434, -1.6576383588431053e-17, -1.6576383588431057e-17, 0.20618556701030927}
};

double quad_ele_linear_jac_inv[4][4] = {
    {0.5, -1.704957883129772e-254, -1.704957883129772e-254, 0.5},
    {0.5, -1.704957883129772e-254, -1.1818212630765742e-125, 0.5},
    {0.5, -1.1818212630765742e-125, -1.1818212630765742e-125, 0.5},
    {0.5, -1.1818212630765742e-125, -1.704957883129772e-254, 0.5}
};
double quad_ele_quadratic_jac_inv[9][4] = {
    {0.5, -1.2702926122619002e-262, -1.2702926122619002e-262, 0.5},
    {0.5, 1.2702926122619002e-262, -4.727285052306297e-125, 0.5},
    {0.5, -4.727285052306297e-125, -4.727285052306297e-125, 0.5},
    {0.5, -4.727285052306297e-125, 1.2702926122619002e-262, 0.5},
    {0.5, 0.0, -2.3636425261531484e-125, 0.5},
    {0.5, -2.3636425261531484e-125, -1.1818212630765742e-125, 0.5},
    {0.5, -1.1818212630765742e-125, -2.3636425261531484e-125, 0.5},
    {0.5, -2.3636425261531484e-125, 0.0, 0.5},
    {0.5, -5.909106315382871e-126, -5.909106315382871e-126, 0.5}
};
double quad_ele_cubic_jac_inv[16][4] = {
    {0.078125, 0.07031250000000001, -0.05408653846153846, 0.10516826923076923},
    {-0.2942416717424917, -0.43855128145059274, -0.4469849599400272, -0.5388183479360914},
    {1.3402309913378234, -1.2993262752646761, -0.3031761308950911, 0.3657362848893163},
    {0.19417475728155342, 0.0, 0.13442867811799852, 0.15384615384615385},
    {-0.3225806451612903, 0.22873900293255134, 0.08064516129032259, 0.12463343108504399},
    {0.24888471472176577, 0.1831415825311106, 0.5447288095797136, 0.023479690068091127},
    {-0.223384702389368, 0.2177293934681182, 0.11876148734624628, -0.6220839813374806},
    {0.0022971343249296367, 0.2526847757422615, -0.18262217883190718, -0.08843967150979153},
    {1.0526315789473688, -8.3790416952842e-17, 0.4809437386569875, -0.17241379310344832},
    {0.39603960396039584, 1.7821782178217822, -0.09900990099009906, 0.5544554455445545},
    {-0.2985074626865671, -0.5970149253731343, -0.8955223880597015, 0.20895522388059706},
    {20.0, 14.0, -60.000000000000014, -40.00000000000001},
    {2.191780821917808, -0.3835616438356165, -0.5479452054794521, 1.0958904109589043},
    {2.0512820512820524, 3.589743589743591, -8.71794871794872, -10.256410256410259},
    {-8.71794871794872, 10.256410256410259, 2.0512820512820524, -3.589743589743591},
    {20.0, 20.0, -5.0, -7.0}
};



void setup_line_elements() {
    struct Sec_Element* tmp1 = malloc(sizeof(struct Sec_Element));
    struct Sec_Element* tmp2 = malloc(sizeof(struct Sec_Element));
    struct Sec_Element* tmp3 = malloc(sizeof(struct Sec_Element));

    if (!tmp1 || !tmp2 || !tmp3) ck_abort_msg("There was an issue in the allocation of the line elements.");

    line_linear = tmp1;
    line_quadratic = tmp2;
    line_cubic = tmp3;

    // Load the nodes now
    struct Sec_Node n1 = {1, 0, 0, 0};
    struct Sec_Node n2 = {2, 3, 0, 0};
    struct Sec_Node n3 = {3, 0.5, 0, 0};
    struct Sec_Node n4 = {4, 2.3, 0, 0};

    struct Sec_Node node_list_linear[2] = {n1, n2};
    struct Sec_Node node_list_quadratic[3] = {n1, n2, n3};
    struct Sec_Node node_list_cubic[4] = {n1, n2, n3, n4};

    create_element(line_linear, SEC_ELE_LINEAR_LINE, node_list_linear, 2);
    create_element(line_quadratic, SEC_ELE_QUADRATIC_LINE, node_list_quadratic, 3);
    create_element(line_cubic, SEC_ELE_CUBIC_LINE, node_list_cubic, 4);

}

void setup_tria_elements() {
    struct Sec_Element* tmp1 = malloc(sizeof(struct Sec_Element));
    struct Sec_Element* tmp2 = malloc(sizeof(struct Sec_Element));
    struct Sec_Element* tmp3 = malloc(sizeof(struct Sec_Element));

    if (!tmp1 || !tmp2 || !tmp3) ck_abort_msg("There was an issue in the allocation of the tria elements.");

    tria_linear = tmp1;
    tria_quadratic = tmp2;
    tria_cubic = tmp3;

    // Load the nodes now
    struct Sec_Node n1, n2, n3, n4, n5, n6, n7, n8, n9, n10;

    n1 = (struct Sec_Node){1, 3, 0, 0};
    n2 = (struct Sec_Node){2, 0, 2, 0};
    n3 = (struct Sec_Node){3, 0, 0, 0};
    struct Sec_Node node_list_linear[3] = {n1, n2, n3};

    n1 = (struct Sec_Node){1, 3, 0, 0};
    n2 = (struct Sec_Node){2, 0, 2, 0};
    n3 = (struct Sec_Node){3, 0, 0, 0};
    n4 = (struct Sec_Node){4, 1, 1, 0};
    n5 = (struct Sec_Node){5, 0, 1, 0};
    n6 = (struct Sec_Node){6, 1, 0, 0};
    struct Sec_Node node_list_quadratic[6] = {n1, n2, n3, n4, n5, n6};

    n1 =  (struct Sec_Node){1, 3, 0, 0};
    n2 =  (struct Sec_Node){2, 0, 2, 0};
    n3 =  (struct Sec_Node){3, 0, 0, 0};
    n4 =  (struct Sec_Node){4, 2.6, 1.3, 0};
    n5 =  (struct Sec_Node){5, 1.3, 2.6, 0};
    n6 =  (struct Sec_Node){6, 0, 2.6, 0};
    n7 =  (struct Sec_Node){7, 0, 1.3, 0};
    n8 =  (struct Sec_Node){8, 1.3, 0, 0};
    n9 =  (struct Sec_Node){9, 2.6, 0, 0};
    n10 = (struct Sec_Node){10, 2, 2, 0};
    struct Sec_Node node_list_cubic[10] = {n1, n2, n3, n4, n5, n6, n7, n8, n9, n10};

    create_element(tria_linear, SEC_ELE_LINEAR_TRIA, node_list_linear, 3);
    create_element(tria_quadratic, SEC_ELE_QUADRATIC_TRIA, node_list_quadratic, 6);
    create_element(tria_cubic, SEC_ELE_CUBIC_TRIA, node_list_cubic, 10);

}

void setup_quad_elements() {
    struct Sec_Element* tmp1 = malloc(sizeof(struct Sec_Element));
    struct Sec_Element* tmp2 = malloc(sizeof(struct Sec_Element));
    struct Sec_Element* tmp3 = malloc(sizeof(struct Sec_Element));

    if (!tmp1 || !tmp2 || !tmp3) ck_abort_msg("There was an issue in the allocation of the quad elements.");

    quad_linear = tmp1;
    quad_quadratic = tmp2;
    quad_cubic = tmp3;

    // Load the nodes now
    struct Sec_Node n1, n2, n3, n4, n5, n6, n7, n8, n9, n10, n11, n12, n13, n14, n15, n16;

    n1 = (struct Sec_Node){1, 0, 0, 0};
    n2 = (struct Sec_Node){2, 4, 0, 0};
    n3 = (struct Sec_Node){3, 4, 4, 0};
    n4 = (struct Sec_Node){4, 0, 4, 0};
    struct Sec_Node node_list_linear[4] = {n1, n2, n3, n4};

    n1 = (struct Sec_Node){1, 0, 0, 0};
    n2 = (struct Sec_Node){2, 4, 0, 0};
    n3 = (struct Sec_Node){3, 4, 4, 0};
    n4 = (struct Sec_Node){4, 0, 4, 0};
    n5 = (struct Sec_Node){5, 2, 0, 0};
    n6 = (struct Sec_Node){6, 4, 2, 0};
    n7 = (struct Sec_Node){7, 2, 4, 0};
    n8 = (struct Sec_Node){8, 0, 2, 0};
    n9 = (struct Sec_Node){9, 2, 2, 0};
    struct Sec_Node node_list_quadratic[9] = {n1, n2, n3, n4, n5, n6, n7, n8, n9};

    n1 =  (struct Sec_Node){1, 0, 0, 0};
    n2 =  (struct Sec_Node){2, 4, 0, 0};
    n3 =  (struct Sec_Node){3, 4, 4, 0};
    n4 =  (struct Sec_Node){4, 0, 4, 0};
    n5 =  (struct Sec_Node){5, 1.5, 0, 0};
    n6 =  (struct Sec_Node){6, 0, 2.6, 0};
    n7 =  (struct Sec_Node){7, 0, 1.3, 0};
    n8 =  (struct Sec_Node){8, 1.3, 0, 0};
    n9 =  (struct Sec_Node){9, 2.6, 0, 0};
    n10 = (struct Sec_Node){10, 2, 2, 0};
    n11 = (struct Sec_Node){11, 2, 2, 0};
    n12 = (struct Sec_Node){12, 2, 2, 0};
    n13 = (struct Sec_Node){13, 2, 2, 0};
    n14 = (struct Sec_Node){14, 2, 2, 0};
    n15 = (struct Sec_Node){15, 2, 2, 0};
    n16 = (struct Sec_Node){16, 2, 2, 0};
    struct Sec_Node node_list_cubic[16] = {n1, n2, n3, n4, n5, n6, n7, n8, n9, n10, n11, n12, n13, n14, n15, n16};

    create_element(quad_linear, SEC_ELE_LINEAR_QUAD, node_list_linear, 4);
    create_element(quad_quadratic, SEC_ELE_QUADRATIC_QUAD, node_list_quadratic, 9);
    create_element(quad_cubic, SEC_ELE_CUBIC_QUAD, node_list_cubic, 16);

}

void teardown_line_elements() {
    free(line_linear);
    free(line_quadratic);
    free(line_cubic);

    line_linear = NULL;
    line_quadratic = NULL;
    line_cubic = NULL;

}

void teardown_tria_elements() {
    free(tria_linear);
    free(tria_quadratic);
    free(tria_cubic);

    tria_linear = NULL;
    tria_quadratic = NULL;
    tria_cubic = NULL;

}

void teardown_quad_elements() {
    free(quad_linear);
    free(quad_quadratic);
    free(quad_cubic);

    quad_linear = NULL;
    quad_quadratic = NULL;
    quad_cubic = NULL;

}

START_TEST(shape_function_line_linear) {
    for (int i = 0; i < line_linear->num_of_nodes; i++) {
        double p = line_ele_linear_points[i];
        double ans = line_linear->shape_func[i](line_linear, p);
        ck_assert_float_eq_tol(ans, 1, TOL);
    }
}
END_TEST

START_TEST(shape_function_line_quadratic) {
    for (int i = 0; i < line_quadratic->num_of_nodes; i++) {
        double p = line_ele_quadratic_points[i];
        double ans = line_quadratic->shape_func[i](line_quadratic, p);
        ck_assert_float_eq_tol(ans, 1, TOL);
    }
}
END_TEST

START_TEST(shape_function_line_cubic) {
    for (int i = 0; i < line_cubic->num_of_nodes; i++) {
        double p = line_ele_cubic_points[i];
        double ans = line_cubic->shape_func[i](line_cubic, p);
        ck_assert_float_eq_tol(ans, 1, TOL);
    }
}
END_TEST

START_TEST(shape_function_tria_linear) {
    for (int i = 0; i < tria_linear->num_of_nodes; i++) {
        double p1 = tria_ele_linear_points[i][0];
        double p2 = tria_ele_linear_points[i][1];
        double ans = tria_linear->shape_func[i](tria_linear, p1, p2);
        ck_assert_float_eq_tol(ans, 1, TOL);
    }
}
END_TEST

START_TEST(shape_function_tria_quadratic) {
    for (int i = 0; i < tria_quadratic->num_of_nodes; i++) {
        double p1 = tria_ele_quadratic_points[i][0];
        double p2 = tria_ele_quadratic_points[i][1];
        double ans = tria_quadratic->shape_func[i](tria_quadratic, p1, p2);
        ck_assert_float_eq_tol(ans, 1, TOL);
    }
}
END_TEST

START_TEST(shape_function_tria_cubic) {
    for (int i = 0; i < tria_cubic->num_of_nodes; i++) {
        double p1 = tria_ele_cubic_points[i][0];
        double p2 = tria_ele_cubic_points[i][1];
        double ans = tria_cubic->shape_func[i](tria_cubic, p1, p2);
        ck_assert_float_eq_tol(ans, 1, TOL);
    }
}
END_TEST

START_TEST(shape_function_quad_linear) {
    for (int i = 0; i < quad_linear->num_of_nodes; i++) {
        double p1 = quad_ele_linear_points[i][0];
        double p2 = quad_ele_linear_points[i][1];
        double ans = quad_linear->shape_func[i](quad_linear, p1, p2);
        ck_assert_float_eq_tol(ans, 1, TOL);
    }
}
END_TEST

START_TEST(shape_function_quad_quadratic) {
    for (int i = 0; i < quad_quadratic->num_of_nodes; i++) {
        double p1 = quad_ele_quadratic_points[i][0];
        double p2 = quad_ele_quadratic_points[i][1];
        double ans = quad_quadratic->shape_func[i](quad_quadratic, p1, p2);
        ck_assert_float_eq_tol(ans, 1, TOL);
    }
}
END_TEST

START_TEST(shape_function_quad_cubic) {
    for (int i = 0; i < quad_cubic->num_of_nodes; i++) {
        double p1 = quad_ele_cubic_points[i][0];
        double p2 = quad_ele_cubic_points[i][1];
        double ans = quad_cubic->shape_func[i](quad_cubic, p1, p2);
        ck_assert_float_eq_tol(ans, 1, TOL);
    }
}
END_TEST

START_TEST(shape_function_gradient_line_linear) {
    for (int i = 0; i < line_linear->num_of_nodes; i++) {
        double p = line_ele_linear_points[i];
        gsl_vector* shp_vec = line_linear->shape_derv[i](line_linear, p);
        double actual_ans = line_ele_linear_shp_grad[i];
        double expected_ans = gsl_vector_get(shp_vec, 0);
        gsl_vector_free(shp_vec);
        ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);


    }

}
END_TEST

START_TEST(shape_function_gradient_line_quadratic) {
    for (int i = 0; i < line_quadratic->num_of_nodes; i++) {
        double p = line_ele_quadratic_points[i];
        gsl_vector* shp_vec = line_quadratic->shape_derv[i](line_quadratic, p);
        double actual_ans = line_ele_quadratic_shp_grad[i];
        double expected_ans = gsl_vector_get(shp_vec, 0);
        gsl_vector_free(shp_vec);
        ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);


    }
}
END_TEST

START_TEST(shape_function_gradient_line_cubic) {
    for (int i = 0; i < line_cubic->num_of_nodes; i++) {
        double p = line_ele_cubic_points[i];
        gsl_vector* shp_vec = line_cubic->shape_derv[i](line_cubic, p);
        double actual_ans = line_ele_cubic_shp_grad[i];
        double expected_ans = gsl_vector_get(shp_vec, 0);
        gsl_vector_free(shp_vec);
        ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);


    }
}
END_TEST

START_TEST(shape_function_gradient_tria_linear) {
    for (int i = 0; i < tria_linear->num_of_nodes; i++) {
        double p1 = tria_ele_linear_points[i][0];
        double p2 = tria_ele_linear_points[i][1];
        gsl_vector* shp_vec = tria_linear->shape_derv[i](tria_linear, p1, p2);
        for (int j = 0; j < 2; j++) {
            double actual_ans = tria_ele_linear_shp_grad[i][j];
            double expected_ans = gsl_vector_get(shp_vec, j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }
        gsl_vector_free(shp_vec);


    }
}
END_TEST

START_TEST(shape_function_gradient_tria_quadratic) {
    for (int i = 0; i < tria_quadratic->num_of_nodes; i++) {
        double p1 = tria_ele_quadratic_points[i][0];
        double p2 = tria_ele_quadratic_points[i][1];
        gsl_vector* shp_vec = tria_quadratic->shape_derv[i](tria_quadratic, p1, p2);
        for (int j = 0; j < 2; j++) {
            double actual_ans = tria_ele_quadratic_shp_grad[i][j];
            double expected_ans = gsl_vector_get(shp_vec, j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_vector_free(shp_vec);

    }
}
END_TEST

START_TEST(shape_function_gradient_tria_cubic) {
    for (int i = 0; i < tria_cubic->num_of_nodes; i++) {
        double p1 = tria_ele_cubic_points[i][0];
        double p2 = tria_ele_cubic_points[i][1];
        gsl_vector* shp_vec = tria_cubic->shape_derv[i](tria_cubic, p1, p2);
        for (int j = 0; j < 2; j++) {
            double actual_ans = tria_ele_cubic_shp_grad[i][j];
            double expected_ans = gsl_vector_get(shp_vec, j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_vector_free(shp_vec);

    }
}
END_TEST

START_TEST(shape_function_gradient_quad_linear) {
    for (int i = 0; i < quad_linear->num_of_nodes; i++) {
        double p1 = quad_ele_linear_points[i][0];
        double p2 = quad_ele_linear_points[i][1];
        gsl_vector* shp_vec = quad_linear->shape_derv[i](quad_linear, p1, p2);
        for (int j = 0; j < 2; j++) {
            double actual_ans = quad_ele_linear_shp_grad[i][j];
            double expected_ans = gsl_vector_get(shp_vec, j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_vector_free(shp_vec);

    }
}
END_TEST

START_TEST(shape_function_gradient_quad_quadratic) {
    for (int i = 0; i < quad_quadratic->num_of_nodes; i++) {
        double p1 = quad_ele_quadratic_points[i][0];
        double p2 = quad_ele_quadratic_points[i][1];
        gsl_vector* shp_vec = quad_quadratic->shape_derv[i](quad_quadratic, p1, p2);
        for (int j = 0; j < 2; j++) {
            double actual_ans = quad_ele_quadratic_shp_grad[i][j];
            double expected_ans = gsl_vector_get(shp_vec, j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_vector_free(shp_vec);

    }
}
END_TEST

START_TEST(shape_function_gradient_quad_cubic) {
    for (int i = 0; i < quad_cubic->num_of_nodes; i++) {
        double p1 = quad_ele_cubic_points[i][0];
        double p2 = quad_ele_cubic_points[i][1];
        gsl_vector* shp_vec = quad_cubic->shape_derv[i](quad_cubic, p1, p2);
        for (int j = 0; j < 2; j++) {
            double actual_ans = quad_ele_cubic_shp_grad[i][j];
            double expected_ans = gsl_vector_get(shp_vec, j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_vector_free(shp_vec);

    }
}
END_TEST


START_TEST(jacobian_line_linear) {
    for (int i = 0; i < line_linear->num_of_nodes; i++) {
        double p = line_ele_linear_points[i];
        gsl_matrix* jac = line_linear->jacobian(line_linear, p);
        double actual_ans = line_ele_linear_jac[i];
        double expected_ans = gsl_matrix_get(jac, 0, 0);
        gsl_matrix_free(jac);
        ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);


    }
}
END_TEST

START_TEST(jacobian_line_quadratic) {
    for (int i = 0; i < line_quadratic->num_of_nodes; i++) {
        double p = line_ele_quadratic_points[i];
        gsl_matrix* jac = line_quadratic->jacobian(line_quadratic, p);
        double actual_ans = line_ele_quadratic_jac[i];
        double expected_ans = gsl_matrix_get(jac, 0, 0);
        gsl_matrix_free(jac);
        ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);


    }
}
END_TEST

START_TEST(jacobian_line_cubic) {
    for (int i = 0; i < line_cubic->num_of_nodes; i++) {
        double p = line_ele_cubic_points[i];
        gsl_matrix* jac = line_cubic->jacobian(line_cubic, p);
        double actual_ans = line_ele_cubic_jac[i];
        double expected_ans = gsl_matrix_get(jac, 0, 0);
        gsl_matrix_free(jac);
        ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);


    }
}
END_TEST

START_TEST(jacobian_tria_linear) {
    for (int i = 0; i < tria_linear->num_of_nodes; i++) {
        double p1 = tria_ele_linear_points[i][0];
        double p2 = tria_ele_linear_points[i][1];
        gsl_matrix* jac = tria_linear->jacobian(tria_linear, p1, p2);
        for (int j = 0; j < 4; j++) {
            int idx_i = floor(j/2.0);
            int idx_j = j%2;
            double actual_ans = tria_ele_linear_jac[i][j];
            double expected_ans = gsl_matrix_get(jac, idx_i, idx_j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_matrix_free(jac);

    }
}
END_TEST

START_TEST(jacobian_tria_quadratic) {
    for (int i = 0; i < tria_quadratic->num_of_nodes; i++) {
        double p1 = tria_ele_quadratic_points[i][0];
        double p2 = tria_ele_quadratic_points[i][1];
        gsl_matrix* jac = tria_quadratic->jacobian(tria_quadratic, p1, p2);
        for (int j = 0; j < 4; j++) {
            int idx_i = floor(j/2.0);
            int idx_j = j%2;
            double actual_ans = tria_ele_quadratic_jac[i][j];
            double expected_ans = gsl_matrix_get(jac, idx_i, idx_j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_matrix_free(jac);

    }
}
END_TEST

START_TEST(jacobian_tria_cubic) {
    for (int i = 0; i < tria_cubic->num_of_nodes; i++) {
        double p1 = tria_ele_cubic_points[i][0];
        double p2 = tria_ele_cubic_points[i][1];
        gsl_matrix* jac = tria_cubic->jacobian(tria_cubic, p1, p2);
        for (int j = 0; j < 4; j++) {
            int idx_i = floor(j/2.0);
            int idx_j = j%2;
            double actual_ans = tria_ele_cubic_jac[i][j];
            double expected_ans = gsl_matrix_get(jac, idx_i, idx_j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_matrix_free(jac);

    }
}
END_TEST

START_TEST(jacobian_quad_linear) {
    for (int i = 0; i < quad_linear->num_of_nodes; i++) {
        double p1 = quad_ele_linear_points[i][0];
        double p2 = quad_ele_linear_points[i][1];
        gsl_matrix* jac = quad_linear->jacobian(quad_linear, p1, p2);
        for (int j = 0; j < 4; j++) {
            int idx_i = floor(j/2.0); 
            int idx_j = j%2;
            double actual_ans = quad_ele_linear_jac[i][j];
            double expected_ans = gsl_matrix_get(jac, idx_i, idx_j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_matrix_free(jac);

    }
}
END_TEST

START_TEST(jacobian_quad_quadratic) {
    for (int i = 0; i < quad_quadratic->num_of_nodes; i++) {
        double p1 = quad_ele_quadratic_points[i][0];
        double p2 = quad_ele_quadratic_points[i][1];
        gsl_matrix* jac = quad_quadratic->jacobian(quad_quadratic, p1, p2);
        for (int j = 0; j < 4; j++) {
            int idx_i = floor(j/2.0); 
            int idx_j = j%2;
            double actual_ans = quad_ele_quadratic_jac[i][j];
            double expected_ans = gsl_matrix_get(jac, idx_i, idx_j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_matrix_free(jac);

    }
}
END_TEST

START_TEST(jacobian_quad_cubic) {
    for (int i = 0; i < quad_cubic->num_of_nodes; i++) {
        double p1 = quad_ele_cubic_points[i][0];
        double p2 = quad_ele_cubic_points[i][1];
        gsl_matrix* jac = quad_cubic->jacobian(quad_cubic, p1, p2);
        for (int j = 0; j < 4; j++) {
            int idx_i = floor(j/2.0); 
            int idx_j = j%2;
            double actual_ans = quad_ele_cubic_jac[i][j];
            double expected_ans = gsl_matrix_get(jac, idx_i, idx_j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_matrix_free(jac);

    }
}
END_TEST


START_TEST(jacobian_inv_line_linear) {
    for (int i = 0; i < line_linear->num_of_nodes; i++) {
        double p = line_ele_linear_points[i];
        gsl_matrix* jac = line_linear->jacobian_inv(line_linear, p);
        double actual_ans = line_ele_linear_jac_inv[i];
        double expected_ans = gsl_matrix_get(jac, 0, 0);
        gsl_matrix_free(jac);
        ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);


    }
}
END_TEST

START_TEST(jacobian_inv_line_quadratic) {
    for (int i = 0; i < line_quadratic->num_of_nodes; i++) {
        double p = line_ele_quadratic_points[i];
        gsl_matrix* jac = line_quadratic->jacobian_inv(line_quadratic, p);
        double actual_ans = line_ele_quadratic_jac_inv[i];
        double expected_ans = gsl_matrix_get(jac, 0, 0);
        gsl_matrix_free(jac);
        ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);


    }
}
END_TEST

START_TEST(jacobian_inv_line_cubic) {
    for (int i = 0; i < line_cubic->num_of_nodes; i++) {
        double p = line_ele_cubic_points[i];
        gsl_matrix* jac = line_cubic->jacobian_inv(line_cubic, p);
        double actual_ans = line_ele_cubic_jac_inv[i];
        double expected_ans = gsl_matrix_get(jac, 0, 0);
        gsl_matrix_free(jac);
        ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);


    }
}
END_TEST

START_TEST(jacobian_inv_tria_linear) {
    for (int i = 0; i < tria_linear->num_of_nodes; i++) {
        double p1 = tria_ele_linear_points[i][0];
        double p2 = tria_ele_linear_points[i][1];
        gsl_matrix* jac = tria_linear->jacobian_inv(tria_linear, p1, p2);
        for (int j = 0; j < 4; j++) {
            int idx_i = floor(j/2.0);
            int idx_j = j%2;
            double actual_ans = tria_ele_linear_jac_inv[i][j];
            double expected_ans = gsl_matrix_get(jac, idx_i, idx_j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_matrix_free(jac);

    }
}
END_TEST

START_TEST(jacobian_inv_tria_quadratic) {
    for (int i = 0; i < tria_quadratic->num_of_nodes; i++) {
        double p1 = tria_ele_quadratic_points[i][0];
        double p2 = tria_ele_quadratic_points[i][1];
        gsl_matrix* jac = tria_quadratic->jacobian_inv(tria_quadratic, p1, p2);
        for (int j = 0; j < 4; j++) {
            int idx_i = floor(j/2.0);
            int idx_j = j%2;
            double actual_ans = tria_ele_quadratic_jac_inv[i][j];
            double expected_ans = gsl_matrix_get(jac, idx_i, idx_j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_matrix_free(jac);

    }
}
END_TEST

START_TEST(jacobian_inv_tria_cubic) {
    for (int i = 0; i < tria_cubic->num_of_nodes; i++) {
        double p1 = tria_ele_cubic_points[i][0];
        double p2 = tria_ele_cubic_points[i][1];
        gsl_matrix* jac = tria_cubic->jacobian_inv(tria_cubic, p1, p2);

        for (int j = 0; j < 4; j++) {
            int idx_i = floor(j/2.0);
            int idx_j = j%2;
            double actual_ans = tria_ele_cubic_jac_inv[i][j];
            double expected_ans = gsl_matrix_get(jac, idx_i, idx_j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_matrix_free(jac);

    }
}
END_TEST

START_TEST(jacobian_inv_quad_linear) {
    for (int i = 0; i < quad_linear->num_of_nodes; i++) {
        double p1 = quad_ele_linear_points[i][0];
        double p2 = quad_ele_linear_points[i][1];
        gsl_matrix* jac = quad_linear->jacobian_inv(quad_linear, p1, p2);
        for (int j = 0; j < 4; j++) {
            int idx_i = floor(j/2.0); 
            int idx_j = j%2;
            double actual_ans = quad_ele_linear_jac_inv[i][j];
            double expected_ans = gsl_matrix_get(jac, idx_i, idx_j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_matrix_free(jac);

    }
}
END_TEST

START_TEST(jacobian_inv_quad_quadratic) {
    for (int i = 0; i < quad_quadratic->num_of_nodes; i++) {
        double p1 = quad_ele_quadratic_points[i][0];
        double p2 = quad_ele_quadratic_points[i][1];
        gsl_matrix* jac = quad_quadratic->jacobian_inv(quad_quadratic, p1, p2);
        for (int j = 0; j < 4; j++) {
            int idx_i = floor(j/2.0); 
            int idx_j = j%2;
            double actual_ans = quad_ele_quadratic_jac_inv[i][j];
            double expected_ans = gsl_matrix_get(jac, idx_i, idx_j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_matrix_free(jac);

    }
}
END_TEST

START_TEST(jacobian_inv_quad_cubic) {
    for (int i = 0; i < quad_cubic->num_of_nodes; i++) {
        double p1 = quad_ele_cubic_points[i][0];
        double p2 = quad_ele_cubic_points[i][1];
        gsl_matrix* jac = quad_cubic->jacobian_inv(quad_cubic, p1, p2);
        for (int j = 0; j < 4; j++) {
            int idx_i = floor(j/2.0); 
            int idx_j = j%2;
            double actual_ans = quad_ele_cubic_jac_inv[i][j];
            double expected_ans = gsl_matrix_get(jac, idx_i, idx_j);
            ck_assert_float_eq_tol(actual_ans, expected_ans, TOL);
        }

        gsl_matrix_free(jac);

    }
}
END_TEST

// Okay. Now set up the test cases
Suite* line_element_test_suite() {
    Suite* s = suite_create("Line Element Kernel Testing");

    TCase* tc_shp_func = tcase_create("Line Element: Shape Functions");
    TCase* tc_shp_grad = tcase_create("Line Element: Shape Functions Gradient (Derivative)");
    TCase* tc_jac = tcase_create("Line Element: Jacobian");
    TCase* tc_jac_inv = tcase_create("Line Element: Jacobian Inverse");
    tcase_add_unchecked_fixture(tc_shp_func, setup_line_elements, teardown_line_elements);
    tcase_add_unchecked_fixture(tc_shp_grad, setup_line_elements, teardown_line_elements);
    tcase_add_unchecked_fixture(tc_jac, setup_line_elements, teardown_line_elements);
    tcase_add_unchecked_fixture(tc_jac_inv, setup_line_elements, teardown_line_elements);

    // Add the unit tests
    tcase_add_test(tc_shp_func, shape_function_line_linear);
    tcase_add_test(tc_shp_func, shape_function_line_quadratic);
    tcase_add_test(tc_shp_func, shape_function_line_cubic);

    tcase_add_test(tc_shp_grad, shape_function_gradient_line_linear);
    tcase_add_test(tc_shp_grad, shape_function_gradient_line_quadratic);
    tcase_add_test(tc_shp_grad, shape_function_gradient_line_cubic);

    tcase_add_test(tc_jac, jacobian_line_linear);
    tcase_add_test(tc_jac, jacobian_line_quadratic);
    tcase_add_test(tc_jac, jacobian_line_cubic);

    tcase_add_test(tc_jac_inv, jacobian_inv_line_linear);
    tcase_add_test(tc_jac_inv, jacobian_inv_line_quadratic);
    tcase_add_test(tc_jac_inv, jacobian_inv_line_cubic);

    // Add the test cases
    suite_add_tcase(s, tc_shp_func);
    suite_add_tcase(s, tc_shp_grad);
    suite_add_tcase(s, tc_jac);
    suite_add_tcase(s, tc_jac_inv);

    return s;
}

Suite* tria_element_test_suite() {
    Suite* s = suite_create("Tria Element Kernel Testing");

    TCase* tc_shp_func = tcase_create("Tria Element: Shape Functions");
    TCase* tc_shp_grad = tcase_create("Tria Element: Shape Functions Gradient (Derivative)");
    TCase* tc_jac = tcase_create("Tria Element: Jacobian");
    TCase* tc_jac_inv = tcase_create("Tria Element: Jacobian Inverse");
    tcase_add_unchecked_fixture(tc_shp_func, setup_tria_elements, teardown_tria_elements);
    tcase_add_unchecked_fixture(tc_shp_grad, setup_tria_elements, teardown_tria_elements);
    tcase_add_unchecked_fixture(tc_jac, setup_tria_elements, teardown_tria_elements);
    tcase_add_unchecked_fixture(tc_jac_inv, setup_tria_elements, teardown_tria_elements);

    // Add the unit tests
    tcase_add_test(tc_shp_func, shape_function_tria_linear);
    tcase_add_test(tc_shp_func, shape_function_tria_quadratic);
    tcase_add_test(tc_shp_func, shape_function_tria_cubic);

    tcase_add_test(tc_shp_grad, shape_function_gradient_tria_linear);
    tcase_add_test(tc_shp_grad, shape_function_gradient_tria_quadratic);
    tcase_add_test(tc_shp_grad, shape_function_gradient_tria_cubic);

    tcase_add_test(tc_jac, jacobian_tria_linear);
    tcase_add_test(tc_jac, jacobian_tria_quadratic);
    tcase_add_test(tc_jac, jacobian_tria_cubic);

    tcase_add_test(tc_jac_inv, jacobian_inv_tria_linear);
    tcase_add_test(tc_jac_inv, jacobian_inv_tria_quadratic);
    tcase_add_test(tc_jac_inv, jacobian_inv_tria_cubic);

    // Add the test cases
    suite_add_tcase(s, tc_shp_func);
    suite_add_tcase(s, tc_shp_grad);
    suite_add_tcase(s, tc_jac);
    suite_add_tcase(s, tc_jac_inv);

    return s;

}

Suite* quad_element_test_suite() {
    Suite* s = suite_create("Quad Element Kernel Testing");

    TCase* tc_shp_func = tcase_create("Quad Element: Shape Functions");
    TCase* tc_shp_grad = tcase_create("Quad Element: Shape Functions Gradient (Derivative)");
    TCase* tc_jac = tcase_create("Quad Element: Jacobian");
    TCase* tc_jac_inv = tcase_create("Quad Element: Jacobian Inverse");
    tcase_add_unchecked_fixture(tc_shp_func, setup_quad_elements, teardown_quad_elements);
    tcase_add_unchecked_fixture(tc_shp_grad, setup_quad_elements, teardown_quad_elements);
    tcase_add_unchecked_fixture(tc_jac, setup_quad_elements, teardown_quad_elements);
    tcase_add_unchecked_fixture(tc_jac_inv, setup_quad_elements, teardown_quad_elements);

    // Add the unit tests
    tcase_add_test(tc_shp_func, shape_function_quad_linear);
    tcase_add_test(tc_shp_func, shape_function_quad_quadratic);
    tcase_add_test(tc_shp_func, shape_function_quad_cubic);

    tcase_add_test(tc_shp_grad, shape_function_gradient_quad_linear);
    tcase_add_test(tc_shp_grad, shape_function_gradient_quad_quadratic);
    tcase_add_test(tc_shp_grad, shape_function_gradient_quad_cubic);

    tcase_add_test(tc_jac, jacobian_quad_linear);
    tcase_add_test(tc_jac, jacobian_quad_quadratic);
    tcase_add_test(tc_jac, jacobian_quad_cubic);

    tcase_add_test(tc_jac_inv, jacobian_inv_quad_linear);
    tcase_add_test(tc_jac_inv, jacobian_inv_quad_quadratic);
    tcase_add_test(tc_jac_inv, jacobian_inv_quad_cubic);

    // Add the test cases
    suite_add_tcase(s, tc_shp_func);
    suite_add_tcase(s, tc_shp_grad);
    suite_add_tcase(s, tc_jac);
    suite_add_tcase(s, tc_jac_inv);

    return s;
}

int main() {
    // Initialize the solver
    init_solver();

    Suite* line_ele_suite = line_element_test_suite();
    Suite* tria_ele_suite = tria_element_test_suite();
    Suite* quad_ele_suite = quad_element_test_suite();

    SRunner* sr = srunner_create(line_ele_suite);
    srunner_add_suite(sr, tria_ele_suite);
    srunner_add_suite(sr, quad_ele_suite);
    srunner_set_fork_status(sr, CK_NOFORK);

    srunner_run_all(sr, CK_NORMAL);
    int failures = srunner_ntests_failed(sr);
    srunner_free(sr);
    
    deinit_solver();

    return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;

    return 0;
}
