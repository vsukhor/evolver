/*************************************************************
*  This file is part of the Surface Evolver source code.     *
*  Programmer:  Ken Brakke, brakke@susqu.edu                 *
*************************************************************/

/******************************************************************
*
*  File:  quantity.c
*
*  Purpose:  General handling of general quantities.
*/

#include "include.h"

int compound_quant_list_head = -1;

/* new system of general quantity allocation */
struct gen_quant *gen_quant_list;
struct gen_quant *gen_quant_free;
int gen_quant_list_max;
int gen_quant_free_left;

/* new system of general instance allocation */
struct method_instance *meth_inst_list;
int meth_inst_list_max;
struct method_instance *meth_inst_free;
int meth_inst_free_left;

// For datafile estimates of needed storage
size_t quantities_predicted;
size_t method_instances_predicted;

/* element setup routines */
typedef void (*setup_fcn_ptr)(struct linsys *,QINFO,int);
void (*q_setup[NUMELEMENTS]) (struct linsys *,QINFO,int) =
 { q_vertex_setup,q_edge_setup,q_facet_setup,q_body_setup,q_facetedge_setup};

struct gen_quant_method basic_gen_methods[] =
{
  {"null_length",EDGE,NEED_SIDE,NOSPEC,NULL, null_length_value, null_length_grad, 
    null_length_hess,NULL},
  {"null_area",FACET,NEED_SIDE,NOSPEC,NULL, null_area_value, null_area_grad, 
    null_area_hess,NULL},
   
  {"edge_tension",EDGE,NEED_SIDE,NOSPEC,q_edge_tension_init,
    q_edge_tension_value, q_edge_tension_gradient, q_edge_tension_hessian,NULL},
  {"edge_length",EDGE,NEED_SIDE,NOSPEC,q_edge_tension_init,
    q_edge_tension_value, q_edge_tension_gradient, q_edge_tension_hessian,NULL},
  {"density_edge_length",EDGE,NEED_SIDE,SPEC_USE_DENSITY,q_edge_tension_init,
    q_edge_tension_value, q_edge_tension_gradient, q_edge_tension_hessian,NULL},
  {"facet_tension",FACET,NEED_SIDE,NOSPEC, q_facet_tension_init,
    q_facet_tension_value, q_facet_tension_gradient, q_facet_tension_hessian,NULL},
  {"facet_area",FACET,NEED_SIDE,NOSPEC, q_facet_tension_init,
      q_facet_tension_value, q_facet_tension_gradient, q_facet_tension_hessian,NULL},
  {"density_facet_area",FACET,NEED_SIDE,SPEC_USE_DENSITY, q_facet_tension_init,
      q_facet_tension_value, q_facet_tension_gradient, q_facet_tension_hessian,NULL},
  {"facet_area_u",FACET,NEED_SIDE,NOSPEC, q_facet_tension_u_init,
      q_facet_tension_u_value, q_facet_tension_u_gradient, 
      q_facet_tension_u_hessian,NULL},
  {"density_facet_area_u",FACET,NEED_SIDE,SPEC_USE_DENSITY,
      q_facet_tension_u_init, q_facet_tension_u_value, 
      q_facet_tension_u_gradient, q_facet_tension_u_hessian,NULL},
  {"pos_area_hess",FACET,NEED_SIDE,NOSPEC, pos_area_hess_init,
      q_facet_tension_value, q_facet_tension_gradient, pos_area_hess,NULL},
  {"sobolev_area",FACET,NEED_SIDE,NOSPEC, sobolev_area_init,
      q_facet_tension_value, q_facet_tension_gradient, sobolev_area_hess,NULL},
  {"dirichlet_area",FACET,NEED_SIDE,NOSPEC, dirichlet_area_init,
      q_facet_tension_value, q_facet_tension_gradient, dirichlet_area_hess,NULL},
  {"wulff_energy",FACET,0,NOSPEC, wulff_method_init,
      facet_wulff_value, facet_wulff_grad, null_q_hess,NULL},
  {"area_square",FACET,NEED_SIDE|LINEAR_ONLY_METHOD,NOSPEC, NULL,
      area_square_value, area_square_gradient, null_q_hess,NULL},
  {"vertex_scalar_integral", VERTEX,ORIENTABLE_METHOD,SPEC_SCALAR, NULL,
      vertex_scalar_integral,vertex_scalar_integral_grad,
      vertex_scalar_integral_hess,NULL},
  {"edge_scalar_integral",EDGE,NEED_SIDE|NEED_GAUSS,SPEC_SCALAR, NULL,
      edge_scalar_integral,edge_scalar_integral_grad,edge_scalar_integral_hess,NULL},
  {"edge_vector_integral",EDGE,NEED_SIDE|NEED_GAUSS|ORIENTABLE_METHOD,
      SPEC_VECTOR, NULL,
      edge_vector_integral,edge_vector_integral_grad,edge_vector_integral_hess,NULL},
  {"edge_general_integral",EDGE,NEED_SIDE|NEED_GAUSS,
        SPEC_SCALAR|SPEC_EXTRADIM, edge_general_init, edge_general_value,
         edge_general_grad,edge_general_hess,NULL},
  {"edge_area",EDGE,ORIENTABLE_METHOD,NOSPEC, NULL, 
      q_edge_area,q_edge_area_grad,q_edge_area_hess,NULL},
  {"edge_torus_area",EDGE,ORIENTABLE_METHOD,NOSPEC, NULL, 
      q_edge_torus_area,q_edge_torus_area_grad,q_edge_torus_area_hess,NULL},
  {"circular_arc_length",EDGE,NEED_SIDE,NOSPEC, circular_arc_length_init, 
      circular_arc_length_value,circular_arc_length_grad,circular_arc_length_hess,NULL},
  {"circular_arc_area",EDGE,ORIENTABLE_METHOD|NEED_SIDE,NOSPEC, circular_arc_area_init, 
      circular_arc_area_value,circular_arc_area_grad,circular_arc_area_hess,NULL},
  {"string_gravity",EDGE,NEED_SIDE|NEED_GAUSS|ORIENTABLE_METHOD|NOT_SIMPLEX_METHOD,
      NOSPEC,string_gravity_init,
      string_gravity_energy,string_gravity_grads,string_gravity_hessian,NULL},
  {"gap_energy",EDGE,NEED_SIDE,NOSPEC,NULL,gap_energy,gap_grads,null_q_hess,NULL},
  {"klein_length",EDGE,LINEAR_ONLY_METHOD,NOSPEC,NULL,klein_length_method,
            klein_length_method_grad,null_q_hess,NULL},
  {"klein_area",FACET,LINEAR_ONLY_METHOD,NOSPEC,NULL,klein_area_method,
            klein_area_method_grad,null_q_hess,NULL},
  {"facet_scalar_integral",FACET,NEED_SIDE|NEED_GAUSS,SPEC_SCALAR, 
      facet_scalar_integral_init, facet_scalar_integral,
      facet_scalar_integral_grad,facet_scalar_integral_hess,NULL},
  {"facet_vector_integral",FACET,NEED_SIDE|NEED_NORMAL|NEED_GAUSS
      |ORIENTABLE_METHOD,
      SPEC_VECTOR, facet_vector_integral_init, facet_vector_integral, 
      facet_vector_integral_grad, facet_vector_integral_hess,NULL},
  {"facet_2form_integral",FACET,NEED_SIDE|NEED_GAUSS|ORIENTABLE_METHOD,
      SPEC_2FORM, facet_2form_integral_init, 
      facet_2form_integral,facet_2form_integral_grad,facet_2form_integral_hess,NULL},
  {"facet_2form_sq_integral",FACET,NEED_SIDE|NEED_GAUSS,
      SPEC_2FORM, facet_2form_sq_integral_init, 
      facet_2form_sq_integral,facet_2form_sq_integral_grad,null_q_hess,NULL},
  {"facet_general_integral",FACET,NEED_SIDE|NEED_NORMAL|NEED_GAUSS,
      SPEC_SCALAR|SPEC_EXTRADIM, facet_general_init, facet_general_value, 
      facet_general_grad, facet_general_hess,NULL},
  {"facet_general_hi_d_integral",FACET,NEED_SIDE|NEED_NORMAL|NEED_GAUSS,
      SPEC_SCALAR|SPEC_EXTRADIM2, facet_general_hi_d_init, facet_general_hi_d_value, 
      facet_general_hi_d_grad, facet_general_hi_d_hess,NULL},
  {"metric_facet_area",FACET,NEED_GAUSS|NEED_SIDE,NOSPEC, metric_area_init, 
      metric_area_value, metric_area_grad, metric_area_hess,NULL},
  {"metric_edge_length",EDGE,NEED_GAUSS|NEED_SIDE,NOSPEC, metric_area_init, metric_area_value, 
      metric_area_grad, metric_area_hess,NULL},
  {"spherical_area",FACET,NEED_SIDE|LINEAR_ONLY_METHOD,NOSPEC, 
      NULL, spherical_area_value,spherical_area_grad,NULL,NULL},
  {"spherical_arc_length",EDGE,NEED_SIDE,NOSPEC, 
      NULL, spherical_arc_length_value,spherical_arc_length_grad,spherical_arc_length_hess,NULL},
  {"spherical_arc_area_n",EDGE,NEED_SIDE|ORIENTABLE_METHOD,NOSPEC, 
     spherical_arc_area_init, spherical_arc_area_n_value,
     spherical_arc_area_n_grad,spherical_arc_area_n_hess,NULL},
  {"spherical_arc_area_s",EDGE,NEED_SIDE|ORIENTABLE_METHOD,NOSPEC, 
     spherical_arc_area_init, spherical_arc_area_s_value,
     spherical_arc_area_s_grad,spherical_arc_area_s_hess,NULL},
  {"facet_volume",FACET,NEED_SIDE|TORUS_MODULO_MUNGE|ORIENTABLE_METHOD,NOSPEC, 
      q_facet_volume_init, q_facet_volume,q_facet_volume_grad,q_facet_volume_hess,NULL},
  {"facet_torus_volume",FACET,NEED_SIDE|TORUS_MODULO_MUNGE|ORIENTABLE_METHOD,
      NOSPEC, NULL, 
      q_facet_torus_volume,q_facet_torus_volume_grad,q_facet_torus_volume_hess,NULL},
  {"simplex_vector_integral",FACET,NEED_SIDE|NEED_GAUSS|ORIENTABLE_METHOD,
      SPEC_VECTOR, simplex_vector_integral_init, simplex_vector_integral, 
      simplex_vector_integral_grad, simplex_vector_integral_hess,NULL},
  {"simplex_k_vector_integral",FACET,NEED_SIDE|NEED_GAUSS|ORIENTABLE_METHOD,
      SPEC_KVECTOR, simplex_k_vector_integral_init, simplex_k_vector_integral, 
      simplex_k_vector_integral_grad, simplex_k_vector_integral_hess,NULL},
  {"edge_k_vector_integral",EDGE,ORIENTABLE_METHOD,
      SPEC_KVECTOR, edge_k_vector_integral_init, edge_k_vector_integral, 
      edge_k_vector_integral_grad, edge_k_vector_integral_hess,NULL},
  {"stress_integral",FACET,NEED_SIDE|NEED_NORMAL,SPEC_SCALAR,
      stress_integral_init,stress_integral, stress_integral_grad, null_q_hess,NULL},
  {"gravity_method",FACET,NEED_SIDE|ORIENTABLE_METHOD,NOSPEC,
      gravity_init,gravity_energy, gravity_grads,gravity_hessian,NULL},
  {"full_gravity_method",FACET,NEED_SIDE|ORIENTABLE_METHOD,NOSPEC,
      full_gravity_init,gravity_energy, gravity_grads,gravity_hessian,NULL},
  {"sqcurve_string",VERTEX,NEED_WINGS|NOT_SIMPLEX_METHOD,NOSPEC,sqcurve_string_init,
      sqcurve_string_value, sqcurve_string_grad,sqcurve_string_hess,NULL},
  {"sqcurve_string_marked",VERTEX,NEED_MARKED_WINGS|NOT_SIMPLEX_METHOD,NOSPEC,sqcurve_string_marked_init,
      sqcurve_string_marked_value, sqcurve_string_marked_grad,sqcurve_string_marked_hess,NULL},
  {"sqcurve2_string",VERTEX,NEED_WINGS|NOT_SIMPLEX_METHOD,NOSPEC,sqcurve2_string_init,
      sqcurve2_string_value, sqcurve2_string_grad,NULL,NULL},
  {"sqcurve3_string",VERTEX,NEED_WINGS|NOT_SIMPLEX_METHOD,NOSPEC,sqcurve3_string_init,
      sqcurve3_string_value, sqcurve3_string_grad,sqcurve3_string_hess,NULL},
  {"sq_mean_curv_cyl",VERTEX,NEED_WINGS|NOT_SIMPLEX_METHOD,NOSPEC,sq_mean_curv_cyl_init,
      sq_mean_curv_cyl_value, sq_mean_curv_cyl_grad,sq_mean_curv_cyl_hess,NULL},
  {"sq_gaussian_curv_cyl",VERTEX,NEED_WINGS|NOT_SIMPLEX_METHOD,NOSPEC,sq_gauss_curv_cyl_init,
      sq_gauss_curv_cyl_value, sq_gauss_curv_cyl_grad,sq_gauss_curv_cyl_hess,NULL},
  {"mean_curvature_integral",EDGE,NEED_SIDE|NEED_WINGS|NOT_SIMPLEX_METHOD,NOSPEC,mean_int_init,
      mean_int_value, mean_int_gradient,mean_int_hessian,NULL},
  {"mean_curvature_integral_A",EDGE,NEED_SIDE|NEED_WINGS|NOT_SIMPLEX_METHOD,NOSPEC,mean_int_a_init,
      mean_int_a_value, mean_int_a_gradient,mean_int_a_hessian,NULL},
  {"gauss_curvature_integral",FACET,NOT_SIMPLEX_METHOD,NOSPEC,gauss_integral_init,
      gauss_int_energy, gauss_int_gradient, null_q_hess ,NULL},
  {"levine_energy",VERTEX,NEED_FULL_STAR|NOT_SIMPLEX_METHOD,NOSPEC,levine_energy_init,
      levine_energy_value, levine_energy_grad, null_q_hess ,NULL},
/*
  {"sq_gauss_curvature",VERTEX,0,NOSPEC,sqgauss_method_init,
      sqgauss_method_value, sqgauss_method_grad, null_q_hess ,NULL},
*/
  {"star_gauss_curvature",VERTEX,NEED_PART_STAR|NOT_SIMPLEX_METHOD,NOSPEC,star_gauss_method_init,
      star_gauss_method_value, star_gauss_method_grad, star_gauss_method_hess ,NULL},
  {"sq_gauss_curvature",VERTEX,NEED_FULL_STAR|NOT_SIMPLEX_METHOD,NOSPEC,star_sqgauss_method_init,
      star_sqgauss_method_value, star_sqgauss_method_grad, 
      star_sqgauss_method_hess ,NULL},
  {"sq_mean_curvature",VERTEX,NOT_SIMPLEX_METHOD,NOSPEC,sqcurve_method_init,
      sqcurve_method_value, sqcurve_method_grad, null_q_hess,
      sqcurve_method_cleanup},
  {"eff_area_sq_mean_curvature",VERTEX,NOT_SIMPLEX_METHOD,NOSPEC,sqcurve_method_init,
      sqcurve_method_value, sqcurve_method_grad, null_q_hess,
      sqcurve_method_cleanup },
  {"normal_sq_mean_curvature",VERTEX,NOT_SIMPLEX_METHOD,NOSPEC,sqcurve_method_init,
      sqcurve_method_value, sqcurve_method_grad, null_q_hess,
      sqcurve_method_cleanup },
  {"star_sq_mean_curvature",VERTEX,NEED_PART_STAR|NOT_SIMPLEX_METHOD,NOSPEC,star_sqcurve_method_init,
      star_sqcurve_method_value, star_sqcurve_method_grad, star_sqcurve_method_hess ,NULL},
  {"star_eff_area_sq_mean_curvature",VERTEX,NEED_PART_STAR|NOT_SIMPLEX_METHOD,NOSPEC,
      star_sqcurve_method_init, star_sqcurve_method_value, 
              star_sqcurve_method_grad, star_sqcurve_method_hess ,NULL},
  {"star_normal_sq_mean_curvature",VERTEX,NEED_PART_STAR|NOT_SIMPLEX_METHOD,NOSPEC,
      star_sqcurve_method_init, star_sqcurve_method_value, 
      star_sqcurve_method_grad, star_sqcurve_method_hess ,NULL},
  {"star_perp_sq_mean_curvature",VERTEX,NEED_PART_STAR|NOT_SIMPLEX_METHOD,NOSPEC,
      star_sqcurve_method_init, star_sqcurve_method_value, 
      star_sqcurve_method_grad, star_sqcurve_method_hess ,NULL},
  {"circle_willmore",EDGE,NEED_WINGS|NEED_SIDE,NOSPEC,
      circle_willmore_init, circle_willmore_value, 
      circle_willmore_grad, circle_willmore_hess ,NULL},
  {"laplacian_mean_curvature",VERTEX,NEED_PART_STAR|LINEAR_ONLY_METHOD,NOSPEC,
      laplacian_mean_curvature_init, laplacian_mean_curvature_value,
      laplacian_mean_curvature_grad, NULL, NULL },
  {"stokes2d",VERTEX,NEED_PART_STAR|LINEAR_ONLY_METHOD|NOT_SIMPLEX_METHOD,NOSPEC, stokes2d_init, 
    stokes2d_value,   stokes2d_grad, stokes2d_hess ,NULL},
  {"stokes2d_laplacian",VERTEX,NEED_PART_STAR|LINEAR_ONLY_METHOD|NOT_SIMPLEX_METHOD,NOSPEC, stokes2d_init, 
    stokes2d_laplacian,   NULL, NULL ,NULL},
  {"hooke_energy",EDGE,NEED_SIDE,NOSPEC,hooke_energy_init,hooke_energy,
      hooke_energy_gradient,hooke_energy_hessian,NULL},
  {"hooke2_energy",EDGE,NEED_SIDE,NOSPEC,hooke2_energy_init,hooke2_energy,
      hooke2_energy_gradient,hooke2_energy_hessian,NULL},
  {"hooke3_energy",EDGE,NEED_SIDE,NOSPEC,hooke3_energy_init,hooke3_energy,
      hooke3_energy_gradient,hooke3_energy_hessian,NULL},
  {"local_hooke_energy",VERTEX,LINEAR_ONLY_METHOD,NOSPEC,local_hooke_init,
      local_hooke, local_hooke_gradient,null_q_hess,NULL},
  {"dihedral_hooke",EDGE,NEED_WINGS|NOT_SIMPLEX_METHOD,NOSPEC,NULL,
      dihedral_hooke_energy, dihedral_hooke_grad, dihedral_hooke_hess ,NULL},
  {"linear_elastic",FACET,NEED_SIDE,NOSPEC,linear_elastic_init,
      linear_elastic_energy, linear_elastic_gradient,linear_elastic_hessian,NULL},
  {"general_linear_elastic",FACET,NEED_SIDE,NOSPEC,general_linear_elastic_init,
      general_linear_elastic_energy, general_linear_elastic_gradient,
      general_linear_elastic_hessian,NULL},
  {"linear_elastic_B",FACET,NEED_SIDE,NOSPEC,linear_elastic_B_init,
      linear_elastic_B_energy, linear_elastic_B_gradient,linear_elastic_B_hessian,NULL},
  {"relaxed_elastic",FACET,NEED_SIDE,NOSPEC,relaxed_elastic_init,
      relaxed_elastic_energy, relaxed_elastic_gradient,relaxed_elastic_hessian,NULL},
  {"relaxed_elastic1",FACET,NEED_SIDE,NOSPEC,relaxed_elastic_init,
      relaxed_elastic1_energy, relaxed_elastic1_gradient,relaxed_elastic1_hessian,NULL},
  {"relaxed_elastic2",FACET,NEED_SIDE,NOSPEC,relaxed_elastic_init,
      relaxed_elastic2_energy, relaxed_elastic2_gradient,relaxed_elastic2_hessian,NULL},
  {"relaxed_elastic_A",FACET,NEED_SIDE,NOSPEC,relaxed_elastic_A_init,
      relaxed_elastic_A_energy, relaxed_elastic_A_gradient,relaxed_elastic_A_hessian,NULL},
  {"relaxed_elastic1_A",FACET,NEED_SIDE,NOSPEC,relaxed_elastic_A_init,
      relaxed_elastic1_A_energy, relaxed_elastic1_A_gradient,relaxed_elastic1_A_hessian,NULL},
  {"relaxed_elastic2_A",FACET,NEED_SIDE,NOSPEC,relaxed_elastic_A_init,
      relaxed_elastic2_A_energy, relaxed_elastic2_A_gradient,relaxed_elastic2_A_hessian,NULL},
  {"dirichlet_elastic",FACET,NEED_SIDE,NOSPEC,dirichlet_elastic_init,
      dirichlet_elastic_energy, dirichlet_elastic_gradient,
      dirichlet_elastic_hessian,NULL},
  {"SVK_elastic",FACET,NEED_SIDE,NOSPEC,SVK_init,
      SVK_energy, SVK_gradient,SVK_hessian,NULL},
  {"neo_hookean",FACET,NEED_SIDE,NOSPEC,Neo_Hookean_init,
      Neo_Hookean_energy, Neo_Hookean_gradient,Neo_Hookean_hessian,NULL},
  {"knot_energy",VERTEX,PAIRS_METHOD,NOSPEC,knot_power_init,knot_energy,
      knot_energy_gradient,knot_energy_hessian,NULL},
  {"charge_gradient",VERTEX,PAIRS_METHOD,NOSPEC,charge_gradient_init,charge_gradient,
      charge_gradient_gradient,null_q_hess,NULL},
  {"uniform_knot_energy",VERTEX,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC,uniform_knot_energy_init,
      uniform_knot_energy, uniform_knot_energy_gradient,null_q_hess,NULL},
  {"uniform_knot_energy_normalizer",VERTEX,LINEAR_ONLY_METHOD,NOSPEC,knot_power_init,
      uniform_normalization, null_q_grad, null_q_hess,NULL},
  {"uniform_knot_normalizer1",VERTEX,LINEAR_ONLY_METHOD,NOSPEC,knot_power_init,
      uniform_normalization, null_q_grad, null_q_hess,NULL},
  {"uniform_knot_normalizer2",VERTEX,LINEAR_ONLY_METHOD,NOSPEC,knot_power_init,
      uniform_binormalization, null_q_grad, null_q_hess,NULL},
  {"edge_knot_energy_normalizer",EDGE,LINEAR_ONLY_METHOD,NOSPEC,knot_power_init,
      edge_normalization, null_q_grad, null_q_hess,NULL},
  {"simon_knot_energy_normalizer",EDGE,LINEAR_ONLY_METHOD,NOSPEC,knot_power_init,
      simon_normalization, null_q_grad, null_q_hess,NULL},
  {"edge_min_knot_energy",EDGE,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC,knot_power_init,
      edge_min_knot_energy, null_q_grad, null_q_hess,NULL},
  {"edge_knot_energy",EDGE,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC,knot_power_init,
      edge_edge_knot_energy, edge_edge_knot_energy_gradient,null_q_hess,NULL},
  {"edge_edge_knot_energy",EDGE,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC,knot_power_init,
      edge_edge_knot_energy, edge_edge_knot_energy_gradient,null_q_hess,NULL},
  {"facet_knot_energy",VERTEX,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC,facet_knot_energy_init,
      facet_knot_energy, facet_knot_energy_gradient,null_q_hess,NULL},
  {"facet_knot_energy_fix",VERTEX,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC,facet_knot_energy_fix_init,
      facet_knot_energy_fix, facet_knot_energy_fix_gradient,null_q_hess,NULL},
  {"bi_surface",VERTEX,LINEAR_ONLY_METHOD|PAIRS_METHOD,SPEC_SCALAR,bi_surface_init,
      bi_surface_energy, bi_surface_gradient,null_q_hess,NULL},
  {"buck_knot_energy",EDGE,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC,knot_power_init,
      buck_knot_energy, buck_knot_energy_gradient,null_q_hess,NULL},
  {"proj_knot_energy",EDGE,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC,knot_power_init,
      proj_knot_energy, proj_knot_energy_gradient,null_q_hess,NULL},
  {"sin_knot_energy",EDGE,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC,NULL,
      sin_knot_energy, sin_knot_energy_gradient,null_q_hess,NULL},
  {"circle_knot_energy",EDGE,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC,NULL,
      circle_knot_energy, circle_knot_energy_gradient,null_q_hess,NULL},
  {"twist",EDGE,LINEAR_ONLY_METHOD,NOSPEC,writhe_init, twist, null_q_grad, null_q_hess,NULL},
  {"writhe",EDGE,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC,writhe_init, writhe, writhe_gradient,null_q_hess,NULL},
  {"average_crossings",EDGE,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC, NULL,
      average_crossing,null_q_grad,null_q_hess,NULL},
  {"sphere_knot_energy",FACET,LINEAR_ONLY_METHOD|PAIRS_METHOD|NOT_SIMPLEX_METHOD,NOSPEC,sphere_knot_energy_init,
      sphere_knot_energy, sphere_knot_energy_gradient,null_q_hess,NULL},
  {"knot_thickness_0",VERTEX,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC, knot_power_init,knot_thickness_0,
         knot_thickness_0_gradient, null_q_hess,NULL},
  {"knot_thickness",VERTEX,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC, NULL,knot_thickness,
         null_q_grad, null_q_hess,NULL},
  {"knot_thickness_p",VERTEX,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC, uniform_knot_energy_init,
        knot_thickness_p, knot_thickness_p_gradient, null_q_hess,NULL},
  {"knot_thickness_p2",VERTEX,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC, uniform_knot_energy_init,
     knot_thickness_p2, knot_thickness_p2_gradient, null_q_hess,NULL},
  {"knot_thickness2",VERTEX,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC, NULL, knot_thickness2,
     null_q_grad, null_q_hess,NULL},
  {"knot_local_thickness",VERTEX,LINEAR_ONLY_METHOD|PAIRS_METHOD|NOT_SIMPLEX_METHOD,NOSPEC, NULL, knot_local_thickness,
     null_q_grad, null_q_hess,NULL},
  {"curvature_function",VERTEX,LINEAR_ONLY_METHOD|NOT_SIMPLEX_METHOD,NOSPEC,curvature_forces_init,
      curvature_forces_energy, curvature_forces,null_q_hess,NULL},
  {"johndust",VERTEX,PAIRS_METHOD,NOSPEC,NULL,johndust_energy,
      johndust_gradient,null_q_hess,NULL},
  {"true_writhe",EDGE,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC,writhe_init, true_writhe, null_q_grad,null_q_hess,NULL},
  {"true_average_crossings",EDGE,LINEAR_ONLY_METHOD|PAIRS_METHOD,NOSPEC, NULL,
      true_average_crossing,null_q_grad,null_q_hess,NULL},
  {"mughal_far_field",EDGE,LINEAR_ONLY_METHOD,NOSPEC,mughal_far_field_init,
      mughal_far_field_energy, mughal_far_field_gradient,null_q_hess,NULL},
  {"ackerman",VERTEX,0,NOSPEC,ackerman_init,ackerman_energy,
      ackerman_forces,null_q_hess,NULL},
  {"carter_energy",FACET,NEED_SIDE|LINEAR_ONLY_METHOD,NOSPEC,carter_energy_init,
      carter_energy, carter_energy_gradient,null_q_hess,NULL},
  {"curvature_binormal",VERTEX,LINEAR_ONLY_METHOD|NOT_SIMPLEX_METHOD,NOSPEC,curvature_binormal_init,
      curvature_binormal_energy, curvature_binormal_force ,null_q_hess,NULL},
  {"ddd_gamma_sq",EDGE,NEED_STRING_STAR|LINEAR_ONLY_METHOD,NOSPEC,ddd_gamma_sq_init,
      ddd_gamma_sq_energy, ddd_gamma_sq_gradient ,null_q_hess,NULL},
  {"sq_torsion",EDGE,NEED_SIDE|NEED_MARKED_WINGS,NOSPEC,sq_torsion_init,
      sq_torsion_energy, sq_torsion_gradient ,null_q_hess,NULL},
   {"bouzidi",FACET,NEED_SURROUNDING_VERTICES,NOSPEC, bouzidi_init,
      bouzidi_value, bouzidi_gradient, bouzidi_hessian,NULL},
  { " ",0,0,0,NULL,NULL,NULL,NULL,NULL}    /* to signal end of array */
};

/*************************************************************************
*
*  function: method_init()
*
*  purpose: do the initialization of a method that is about to be used.
*           Refuses a method that is for the linear model only when the 
*           model is another one, and one that needs facet-edges in the
*           simplex model, which has none. The check has to be here, since 
*           the model may change after the method is declared.
*/

static void method_init(struct gen_quant_method *gm, int mode, MIPTR mi)
{
  if ( (gm->flags & LINEAR_ONLY_METHOD) && (web.modeltype != LINEAR) )
  { sprintf(errmsg,"Method %s is only for the LINEAR model.\n",gm->name);
    kb_error(6102,errmsg,RECOVERABLE);
  }
  if ( (gm->flags & NOT_SIMPLEX_METHOD) && (web.representation == SIMPLEX) )
  { sprintf(errmsg,"Method %s needs the edges and facets of the STRING or SOAPFILM\n"
      "model, so it cannot be used in the SIMPLEX model.\n",gm->name);
    kb_error(6118,errmsg,RECOVERABLE);
  }
  if ( gm->flags & PAIRS_METHOD )
    check_unwrapped(gm->name);
  if ( gm->init )
    (*gm->init)(mode,mi);
} // end method_init()

/*************************************************************************
*
*  function: pairs_start()
*
*  purpose: Get unwrapped coordinates if there is any method that compares
*           pairs of elements.  Done at the start of every calculation, even
*           one that uses no such method, since that may evaluate one for 
*           an element in some formula while several threads are running.
*/

static void pairs_start(void)
{ int k;
  struct method_instance *mi;

  for ( k = LOW_INST ; k < meth_inst_count ; k++ )
  { mi = METH_INSTANCE(k);
    if ( mi->flags & Q_DELETED ) continue;
    if ( basic_gen_methods[mi->gen_method].flags & PAIRS_METHOD )
    { unwrap_vertices();
      return;
    }
  }
} // end pairs_start()

/*************************************************************************
*
*  function: pairs_attribute_start()
*
*  purpose: Get unwrapped coordinates for the value of one element, since 
*           vertices may have moved after the last calculation.  Other 
*           threads than the main one only run during a calculation, and
*           use what that has.
*/

static void pairs_attribute_start(struct gen_quant_method *gm)
{
  if ( !(gm->flags & PAIRS_METHOD) ) return;
#ifdef THREADS
  if ( !threadflag || (this_thread == main_thread_id) )
#endif
    unwrap_vertices();
  check_unwrapped(gm->name);
} // end pairs_attribute_start()

/*********************************************************************/


/*************************************************************************
*
*  function: quantity_init()
*
*  purpose: initialize quantity structures for a surface
*/

void quantity_init(void)
{ int k;

  /* set lists to empty; memory deallocation taken care of by global
     permanent memory freeing at the start of each new surface */
  gen_quant_count = 0;
  gen_quant_list_max = 0;
  gen_quant_free_head = -1;
  gen_quant_list = NULL;

  meth_inst_list = NULL;
  meth_inst_list_max = 0;
  meth_inst_count = 0;
  meth_inst_free_head = -1;

  compound_quant_list_head = -1;

  for ( k = 0 ; k < NUMELEMENTS ; k++ ) 
  { quant_flags[k] = 0;
    global_meth_inst_count[k] = 0;
  }
  memset((char*)global_meth_inst,0,sizeof(global_meth_inst));
} // end quantity_init()

/*************************************************************************
*
* function: find_quantity()
*
* purpose: find existing quantity by name in globals table.
*
* return: quantity number, or -1 if not found.
*/

int find_quantity(char *name)
{ int q;

  q = lookup_global_hash(name,0,QUANTITYNAME,HASH_LOOK);
  if ( (q & NAMETYPEMASK) == QUANTITYNAME )
    return q & INDEXMASK;

  return -1;
} // end find_quantity()

/*************************************************************************
*
* function: find_method_instance()
*
* purpose: find existing instance by name
*
* return: instance number, or -1 if not found.
*/

int find_method_instance(char *name)
{ int n;
  
  n = lookup_global_hash(name,0,METHODNAME,HASH_LOOK);
  if ( (n & NAMETYPEMASK) == METHODNAME )
    return n & INDEXMASK;

  return -1;
} // end find_method_instance()

/*************************************************************************
*
* function: new_quantity_alloc()
*
* purpose: return number of free quantity, expanding list if 
*          necessary.
*/

int new_quantity_alloc(void)
{ int retval;

  if ( gen_quant_free_head < 0 )
  { int old_max = gen_quant_list_max;
    int i;

    if ( gen_quant_list_max == 0 )
    { if ( quantities_predicted )
        gen_quant_list_max = quantities_predicted;
     else
       gen_quant_list_max = 1000;
    }
    else gen_quant_list_max *= 2;
    gen_quant_list = (struct gen_quant*)kb_realloc((char*)gen_quant_list,
         gen_quant_list_max*sizeof(struct gen_quant));
    gen_quant_free_head = old_max;
    for ( i = old_max ; i < gen_quant_list_max-1 ; i++ )
       GEN_QUANT(i)->next = i+1;
    GEN_QUANT(gen_quant_list_max-1)->next = -1;
  }

  retval = (int)gen_quant_free_head;
  gen_quant_free_head = GEN_QUANT(retval)->next;
  memset(GEN_QUANT(retval),0,sizeof(struct gen_quant));

  if ( retval >= gen_quant_count )
    gen_quant_count = retval+1;

  return retval;
 
} // end new_quantity_alloc()

/*************************************************************************
*  Function: free_quantity()
*
*  Purpose: Put quantity back on free list, after speculative 
*           allocation or body dissolve, say.
*/

void free_quantity(struct gen_quant *q)
{ if ( q->flags & Q_DELETED )
    return;
  q->next = (int)gen_quant_free_head;
  q->flags = Q_DELETED;
  lookup_global_hash(q->name,0,QUANTITYNAME,HASH_DELETE);
  q->name[0] = 0;
  gen_quant_free_head = (int)(q - gen_quant_list);
} // end free_quantity()

/*************************************************************************
*
*  Undoing the definition of a quantity, method instance, constraint or 
*  boundary by a command, if there is an error in it. Otherwise what was 
*  already set up would stay, with missing or partly parsed integrands that 
*  crash when evaluated.
*  Only the main thread parses commands.
*/

static struct {
  int active;      /* whether in a definition */
  int errors;      /* number of errors so far */
  int quant;       /* quantity being defined, -1 if none yet */
  int new_quant;   /* whether it did not exist before */
  struct gen_quant old_quant;  /* as before, if it did */
  int con;         /* constraint being defined, -1 if none yet */
  struct constraint old_con;   /* as before; a command may redefine it */
  int bdry;        /* boundary being defined, -1 if none yet */
  struct boundary old_bdry;    /* as before; a command may redefine it */
  /* to restore */
  int global_count;
  int con_global_count;
  int constr_flag;
  int convex_flag;
  int one_sided;
} definition;

/*************************************************************************
*
*  function: definition_start()
*
*  purpose: Start of a definition in a command.
*/
void definition_start(void)
{ memset(&definition,0,sizeof(definition));
  definition.active = 1;
  definition.quant = -1;
  definition.con = -1;
  definition.bdry = -1;
  definition.global_count = web.global_count;
  definition.con_global_count = web.con_global_count;
  definition.constr_flag = web.constr_flag;
  definition.convex_flag = web.convex_flag;
  definition.one_sided = one_sided_present;
} // end definition_start()

/*************************************************************************
*
*  function: definition_save_constraint(), definition_save_boundary()
*
*  purpose: Save what a command is about to define or redefine.
*  return:  1 if saved, so the caller must not free its expressions,
*           0 if not in a command.
*/
int definition_save_constraint(int cnum)
{ if ( !definition.active ) return 0;
  definition.con = cnum;
  definition.old_con = *get_constraint(cnum);
  return 1;
} // end definition_save_constraint()

int definition_save_boundary(int bnum)
{ if ( !definition.active ) return 0;
  definition.bdry = bnum;
  definition.old_bdry = web.boundaries[bnum];
  return 1;
} // end definition_save_boundary()

/*************************************************************************
*
*  function: definition_error()
*
*  purpose: Called by kb_error() for errors, since not all of them jump.
*/
void definition_error(void)
{ definition.errors++;
} // end definition_error()

/*************************************************************************
*
*  function: definition_free_expr()
*
*  purpose: Free expression, perhaps one whose parsing was interrupted. In
*           that case it has no root yet, and command() or kb_error() will 
*           free its list.
*/
static void definition_free_expr(struct expnode *ex)
{ if ( ex == NULL ) return;
  if ( ex->start && !ex->root )
    ex->start = NULL;
  else
    free_expr(ex);
} // end definition_free_expr()

/*************************************************************************
*
*  function: definition_free_constraint(), definition_free_boundary()
*
*  purpose: Free the expressions of a constraint or boundary. All its expnode
*           structures are in one block.
*/
static void definition_free_constraint(struct constraint *con)
{ int i;
  if ( con->formula == NULL ) return;
  definition_free_expr(con->formula);
  for ( i = 0 ; i < MAXCONCOMP ; i++ )
  { definition_free_expr(con->convect[i]);
    definition_free_expr(con->envect[i]);
  }
  myfree((char*)con->formula);
} // end definition_free_constraint()

static void definition_free_boundary(struct boundary *bdry)
{ int i;
  if ( bdry->coordf[0] == NULL ) return;
  for ( i = 0 ; i < MAXCOORD ; i++ )
  { definition_free_expr(bdry->coordf[i]);
    definition_free_expr(bdry->convect[i]);
    definition_free_expr(bdry->envect[i]);
  }
  myfree((char*)bdry->coordf[0]);
} // end definition_free_boundary()

/*************************************************************************
*
*  function: definition_move_exprs()
*
*  purpose: After a constraint or boundary was redefined, put the new expnode
*           structures in place of the old ones, which are empty by now. If
*           everything has been converted to quantities, the method instances 
*           for energy and content point to them. An instance whose integrand 
*           is gone is turned off by its modulus.
*/
static void definition_move_exprs(
  struct expnode *oldbase,  /* old block */
  struct expnode *newbase,  /* new block, deallocated */
  int count
)
{ int k;

  memcpy((char*)oldbase,(char*)newbase,count*sizeof(struct expnode));
  myfree((char*)newbase);
  for ( k = LOW_INST ; k < meth_inst_count ; k++ )
  { struct method_instance *mi = METH_INSTANCE(k);
    if ( (mi->flags & Q_DELETED) || !mi->expr[0] ) continue;
    if ( (mi->expr[0] < oldbase) || (mi->expr[0] >= oldbase+count) ) continue;
    if ( mi->expr[0]->start == NULL )
      mi->modulus = 0.0;
    else if ( mi->modulus == 0.0 )
      mi->modulus = 1.0;
  }
} // end definition_move_exprs()

/*************************************************************************
*
*  function: definition_redo_constraint(), definition_redo_boundary()
*
*  purpose: Finish the definition of a constraint or boundary which may have 
*           been defined before. A mere declaration does not undefine it.
*/
static void definition_redo_constraint(void)
{ struct constraint *con = get_constraint(definition.con);
  struct constraint *old = &definition.old_con;
  struct expnode *base = con->formula;
  int i;

  if ( old->formula == NULL ) return;
  if ( base == NULL )
  { *con = *old;
    return;
  }
  free_expr(old->formula);
  for ( i = 0 ; i < MAXCONCOMP ; i++ )
  { free_expr(old->convect[i]);
    free_expr(old->envect[i]);
  }
  definition_move_exprs(old->formula,base,1+2*MAXCONCOMP);
  con->formula = old->formula;
  for ( i = 0 ; i < MAXCONCOMP ; i++ )
  { con->convect[i] = old->convect[i];
    con->envect[i] = old->envect[i];
  }
  con->energy_method = old->energy_method;
  con->attr |= old->attr & USURPED_BY_QUANTITY;
} // end definition_redo_constraint()

static void definition_redo_boundary(void)
{ struct boundary *bdry = web.boundaries + definition.bdry;
  struct boundary *old = &definition.old_bdry;
  struct expnode *base = bdry->coordf[0];
  int i;

  if ( old->coordf[0] == NULL ) return;
  if ( base == NULL )
  { *bdry = *old;
    return;
  }
  for ( i = 0 ; i < MAXCOORD ; i++ )
  { free_expr(old->coordf[i]);
    free_expr(old->convect[i]);
    free_expr(old->envect[i]);
  }
  definition_move_exprs(old->coordf[0],base,SDIM+2*MAXCOORD);
  for ( i = 0 ; i < MAXCOORD ; i++ )
  { bdry->coordf[i] = old->coordf[i];
    bdry->convect[i] = old->convect[i];
    bdry->envect[i] = old->envect[i];
  }
  bdry->energy_method = old->energy_method;
  bdry->attr |= old->attr & USURPED_BY_QUANTITY;
} // end definition_redo_boundary()

/*************************************************************************
*
*  function: definition_end()
*
*  purpose: End of a definition in a command. Undoes it if it had errors.
*  return:  1 if defined, 0 if undone.
*/
int definition_end(void)
{ int k;

  if ( definition.errors )
  { definition_abort();
    return 0;
  }
  for ( k = LOW_INST ; k < meth_inst_count ; k++ )
    METH_INSTANCE(k)->flags2 &= 
          ~(METH_IN_DEFINITION|METH_WAS_FORWARD|METH_MADE_GLOBAL);
  if ( definition.con >= 0 )
    definition_redo_constraint();
  if ( definition.bdry >= 0 )
    definition_redo_boundary();
  definition.active = 0;
  return 1;
} // end definition_end()

/*************************************************************************
*
*  function: definition_abort()
*
*  purpose: Undo a definition in a command, if there is an unfinished one.
*/
void definition_abort(void)
{ int k,i,j;
  int qnum = definition.quant;

  if ( !definition.active ) return;
  definition.active = 0;
  datafile_flag = NOT_DATAFILE;  /* was pretending */
  reading_comp_quant_flag = 0;
  boundary_expr_flag = 0;
  cur_quant = -1;

  /* the names of constraints and boundaries are global variables */
  if ( web.global_count > definition.global_count )
    rewind_globals(definition.global_count);

  if ( definition.con >= 0 )
  { struct constraint *con = get_constraint(definition.con);
    definition_free_constraint(con);
    *con = definition.old_con;
    if ( (con->attr & IN_USE) && !con->formula )
      con->attr |= CON_FORWARD_DEF;  /* cleared before saving */
    while ( (web.highcon >= 0) && 
                     !(get_constraint(web.highcon)->attr & IN_USE) )
      web.highcon--;
    web.con_global_count = definition.con_global_count;
    web.constr_flag = definition.constr_flag;
    web.convex_flag = definition.convex_flag;
    one_sided_present = definition.one_sided;
  }

  if ( definition.bdry >= 0 )
  { struct boundary *bdry = web.boundaries + definition.bdry;
    definition_free_boundary(bdry);
    *bdry = definition.old_bdry;
    while ( (web.highbdry >= 0) && 
                     !(web.boundaries[web.highbdry].attr & IN_USE) )
      web.highbdry--;
    web.convex_flag = definition.convex_flag;
  }

  for ( k = LOW_INST ; k < meth_inst_count ; k++ )
  { struct method_instance *mi = METH_INSTANCE(k);

    if ( mi->flags & Q_DELETED ) continue;

    /* detach from the quantity */
    if ( qnum >= 0 )
    { int compound = 0;
      for ( i = 0, j = 0 ; i < MMAXQUANTS ; i++ )
      { if ( mi->quants[i] == qnum ) continue;
        if ( (mi->quants[i] >= 0) && 
                      (GEN_QUANT(mi->quants[i])->flags & Q_COMPOUND) ) 
          compound = 1;
        mi->quants[j] = mi->quants[i];
        mi->quants_index[j++] = mi->quants_index[i];
      }
      if ( (j < MMAXQUANTS) && !compound )
        mi->flags &= ~Q_COMPOUND;
      for ( ; j < MMAXQUANTS ; j++ )
        mi->quants[j] = -1;
    }

    if ( mi->flags2 & METH_MADE_GLOBAL )
    { int *list = global_meth_inst[mi->type];
      int count = global_meth_inst_count[mi->type];
      for ( i = 0, j = 0 ; i < count ; i++ )
        if ( list[i] != k )
          list[j++] = list[i];
      global_meth_inst_count[mi->type] = j;
      mi->flags &= ~GLOBAL_INST;
      mi->flags2 &= ~METH_MADE_GLOBAL;
    }

    if ( mi->flags2 & METH_IN_DEFINITION )
    { int forward = mi->flags2 & METH_WAS_FORWARD;
      for ( i = 0 ; i < MAXMEXPR ; i++ )
        if ( mi->expr[i] )
          definition_free_expr(mi->expr[i]);
      if ( mi->expr[0] )
        myfree((char*)mi->expr[0]);  /* all are in one block */
      memset((char*)mi->expr,0,sizeof(mi->expr));
      mi->flags2 = 0;
      if ( forward )
        mi->flags = Q_FORWARD_DEF;
      else
        free_method_instance(mi);
    }
  }

  if ( qnum >= 0 )
  { struct gen_quant *q = GEN_QUANT(qnum);
    int *link;

    for ( link = &compound_quant_list_head ; *link >= 0 ; 
                                link = &(GEN_QUANT(*link)->next_compound) )
      if ( *link == qnum )
      { *link = q->next_compound;
        break;
      }
    definition_free_expr(&q->expr);
    if ( q->meth_inst )
      myfree((char*)q->meth_inst);
    q->meth_inst = NULL;
    q->method_count = q->meth_inst_alloc = 0;
    if ( definition.new_quant )
      free_quantity(q);
    else
      *q = definition.old_quant;
  }
} // end definition_abort()

/*************************************************************************
*
*  function: new_quantity()
*
*  purpose:  set up new named quantity.
*            returns number of new quantity.
*            If already exists, returns number, does not re-initialize.
*/

int new_quantity(
  char *name,  /* identifying name for this quantity */
  int mode /* Q_ENERGY, Q_FIXED, Q_CONSERVED, or Q_INFO */
)
{ int q=0;  /* new structure */
  int g;  /* hash return */
 
  /* check to see if name used, and add if not */
  g = lookup_global_hash(name,0,QUANTITYNAME,0);
  if ( g != 0 )
  { int qq = g & INDEXMASK;
    if ( datafile_flag == IN_DATAFILE )
    { if ( (GEN_QUANT(qq)->flags & Q_FORWARD_DEF) || addload_flag )
      { 
        q = qq;
        definition.old_quant = *GEN_QUANT(q);
        definition.new_quant = 0;
      }
      else
      { 
        sprintf(errmsg,"'%s' already declared.\n",name);
        kb_error(1555,errmsg,RECOVERABLE);
      }
    }
  }
  else /* need to allocate new structure */
  { 
    /* initialize */
    q = new_quantity_alloc(); 
    definition.new_quant = 1;
    g = lookup_global_hash(name,q,QUANTITYNAME,HASH_ADD);
    GEN_QUANT(q)->num = q;
    GEN_QUANT(q)->modulus = 1.0;
    GEN_QUANT(q)->timestamp = -1;
    GEN_QUANT(q)->tolerance = -1.0;
    kb_strncpy(GEN_QUANT(q)->name,name,sizeof(GEN_QUANT(q)->name));
  }
    
  GEN_QUANT(q)->flags = mode;
  definition.quant = q;
  return q;
} // end new_quantity()

/*************************************************************************
*
* function: new_method_instance_alloc()
*
* purpose: return number of free method instance, expanding list if 
*          necessary.
*/

int new_method_instance_alloc(void)
{ int retval;

  if ( meth_inst_free_head <= 0 )
  { int old_max = meth_inst_list_max;
    int i;

    if ( meth_inst_list_max == 0 )
    { if ( method_instances_predicted )
         meth_inst_list_max = method_instances_predicted;
      else
         meth_inst_list_max = 1000;
    }
    else meth_inst_list_max *= 2;
    meth_inst_list = (struct method_instance*)kb_realloc((char*)meth_inst_list,
         meth_inst_list_max*sizeof(struct method_instance));
    meth_inst_free_head = (old_max == 0) ? LOW_INST : old_max;
    for ( i = old_max ; i < meth_inst_list_max-1 ; i++ )
       METH_INSTANCE(i)->next = i+1;
  }

  retval = (int)meth_inst_free_head;
  meth_inst_free_head = METH_INSTANCE(retval)->next;
  memset(METH_INSTANCE(retval),0,sizeof(struct method_instance));

  if ( retval >= meth_inst_count )
    meth_inst_count = retval+1;

  return retval;
 
} // end new_method_instance_alloc()

/*************************************************************************
*  Function: free_method_instance()
*
*  Purpose: Put method instance back on free list, after speculative 
*           allocation or body dissolve, say.
*/

void free_method_instance(struct method_instance *mi)
{ if ( mi->flags & Q_DELETED )
    return;
  mi->next = (int)meth_inst_free_head;
  mi->flags = Q_DELETED;
  if ( mi->name[0] )
  { lookup_global_hash(mi->name,0,METHODNAME,HASH_DELETE);
    mi->name[0] = 0;
  }
  meth_inst_free_head = (int)(mi - meth_inst_list);
}

/*************************************************************************
*
*  function: new_method_instance()
*
*  purpose:  set up new method instance.
*            If already exists, then returns instance number; 
*               does not re-initialize.
*  return:    index of new instance in METH_INST list
*                
*/

int new_method_instance(
  char *meth_name,
  char *inst_name
)
{ struct method_instance *m; /*  new instance */

  struct gen_quant_method *gm=NULL;
  int j,n=0,nb;
  int inst_num; /* number of new instance */
  int g; /* hash return */

  if ( meth_name )
  {
    nb =  sizeof(basic_gen_methods)/sizeof(struct gen_quant_method);

    for ( gm = basic_gen_methods,n = 0 ; n < nb ; n++,gm++ )
      if ( stricmp(gm->name,meth_name) == 0 ) break;
    if ( n >= nb )
    { sprintf(errmsg,"No method '%s' exists.\n",meth_name);
      kb_error(1559,errmsg,DATAFILE_ERROR); return -1; 
    }
  }
  
  inst_num = new_method_instance_alloc();
  m = METH_INSTANCE(inst_num);
  memset(m,0,sizeof(struct method_instance));
  m->self_id = METHBASE + inst_num;
  m->modulus = 1.0;
  m->gen_method = n;
  for ( j = 0 ; j < MMAXQUANTS ; j++ )
    m->quants[j] = -1; /* not attached to quantity yet */
  m->timestamp = -1;
  if ( definition.active )
    m->flags2 |= METH_IN_DEFINITION;
  if ( gm ) 
  { m->type = gm->type;
    if ( gm->spec_flags & SPEC_USE_DENSITY )
      m->flags |= USE_DENSITY;
   }
  if ( strlen(inst_name) >= MNAMESIZE )
  { sprintf(errmsg,"Method name too long: %s\n",inst_name);
    kb_error(2856,errmsg,RECOVERABLE);
  }
  kb_strncpy(m->name,inst_name,sizeof(m->name));

  g = lookup_global_hash(inst_name,inst_num,METHODNAME,HASH_ADD);
  if ( g != 0 )
  { int inum = g & INDEXMASK;
    
    // Oops. So deallocate

    if ( datafile_flag == IN_DATAFILE )
    { if ( (METH_INSTANCE(inum)->flags & Q_FORWARD_DEF) || addload_flag )
      { if ( definition.active && (METH_INSTANCE(inum)->flags & Q_FORWARD_DEF) )
          m->flags2 |= METH_WAS_FORWARD;
        *METH_INSTANCE(inum) = *m; /* copy over initialization */
        inst_num = inum;
        METH_INSTANCE(inum)->self_id = METHBASE + inst_num;
      }
      else
      { sprintf(errmsg,"'%s' already declared.\n",inst_name);
        m->name[0] = 0;  // so don't delete name from hash table
        free_method_instance(m);
        kb_error(2503,errmsg,RECOVERABLE);
      }
    }
    m->name[0] = 0;  // so don't delete name from hash table
    free_method_instance(m);
  }

  return inst_num;

} // end new_method_instance()

/*************************************************************************
*
*  function: dup_method_instance()
*
*  purpose:  set up new method instance which is a duplicate of an.
*           existing method instance.  Meant for user-defined
*           area_method or volume_method applied to multiple bodies.
*
*  return:    index of new instance in METH_INST list, or -1 if old not found
*                
*/

int dup_method_instance(
  char *old_inst_name, // input
  char *new_inst_name  // input
)
{ struct method_instance *m; /*  new instance */
  int j;
  int inst_num; /* number of new instance */
  int g; /* hash return */
  int old_inst_num;

  // find old instance
  g = lookup_global_hash(old_inst_name,0,METHODNAME,HASH_LOOK);
  if ( g != 0 )
    old_inst_num = g & INDEXMASK;
  else
    return -1;
 
  inst_num = new_method_instance_alloc();
  m = METH_INSTANCE(inst_num);
  *m = *METH_INSTANCE(old_inst_num);
  m->self_id = METHBASE + inst_num;
  for ( j = 0 ; j < MMAXQUANTS ; j++ )
    m->quants[j] = -1; /* not attached to quantity yet */
  m->timestamp = -1;
  if ( strlen(new_inst_name) >= MNAMESIZE )
  { sprintf(errmsg,"Method name too long: %s\n",new_inst_name);
    kb_error(2504,errmsg,RECOVERABLE);
  }
  kb_strncpy(m->name,new_inst_name,sizeof(m->name));

  g = lookup_global_hash(new_inst_name,inst_num,METHODNAME,HASH_ADD);
  if ( g != 0 )
  { int inum = g & INDEXMASK;
    
    // Oops. So deallocate

    if ( datafile_flag == IN_DATAFILE )
    { if ( (METH_INSTANCE(inum)->flags & Q_FORWARD_DEF) || addload_flag )
      { *METH_INSTANCE(inum) = *m; /* copy over initialization */
        inst_num = inum;
        METH_INSTANCE(inum)->self_id = METHBASE + inst_num;
      }
      else
      { sprintf(errmsg,"'%s' already declared.\n",new_inst_name);    
        kb_error(1558,errmsg,RECOVERABLE);
      }
    }
    free_method_instance(m);
  }

  return inst_num;

} // end dup_method_instance()

/*********************************************************************
*
*  function: add_standard_quantity()
*
*  purpose: for common quantities, creates method instance
*              and quantity.  Global energy only.
*/

int add_standard_quantity(
  char *meth_name,  /* name of method (not instance) */
  REAL modulus
)
{
  int mi;
  int q;
  char inst_name[40];

  strncpy(inst_name,meth_name,25);
  strcat(inst_name,"_inst");
  mi = new_method_instance(meth_name,inst_name);
  q = new_quantity(meth_name,Q_ENERGY);
  attach_method_num(q,mi);
  apply_method(NULLID,inst_name);
  METH_INSTANCE(mi)->modulus = 1.0;
  GEN_QUANT(q)->modulus = modulus;
  GEN_QUANT(q)->flags |= STANDARD_QUANTITY;
 
  return q;
} // end add_standard_quantity()

/*********************************************************************
*
* function: attach_method()
*
* purpose: attach named method instance to quantity
*
* return: instance number
*/


int attach_method(
  int quantnum,
  char *meth_name
)
{ 
  int inst_num;

  inst_num = find_method_instance(meth_name);
  if ( inst_num < 0 )
  { sprintf(errmsg,"Undefined method instance '%s'. \n",meth_name);
    kb_error(1562,errmsg,DATAFILE_ERROR); return -1; 
  }
  return attach_method_num(quantnum,inst_num);
} // end attach_method()

/*********************************************************************
*
* function: attach_method_num()
*
* purpose: attach method instance to quantity by number
*
* return: instance number
*/
int attach_method_num(
  int quantnum,
  int inst_num
)
{ struct method_instance *m = METH_INSTANCE(inst_num);
  struct gen_quant_method *gm;
  struct gen_quant *quant = GEN_QUANT(quantnum);
  int i;

  if ( (inst_num < 0) || (inst_num >= meth_inst_count) )
   kb_error(2446,
    "Internal error: Unknown method number in attach_method_num().\n",
     RECOVERABLE);

  for ( i = 0 ; i < MMAXQUANTS ; i++ )
  { if ( m->quants[i] == quantnum )
      break;
    if ( m->quants[i] == -1 )
    {  m->quants[i] = quant->num;
       break;
    }
  }
  if ( i == MMAXQUANTS )
  { sprintf(errmsg,"%s: Sorry, but for now, a method instance can only belong to %d quantities.\n",
       m->name, MMAXQUANTS);
    kb_error(1564,errmsg,DATAFILE_ERROR);
  }

  gm = basic_gen_methods + m->gen_method;
  if ( (gm->gradient==NULL) && (quant->flags & (Q_ENERGY|Q_FIXED|Q_CONSERVED)) )
  { sprintf(errmsg,"Sorry; method %s does not have a gradient available.\n",gm->name);
    kb_error(1565,errmsg,DATAFILE_ERROR);
  }
  for ( i = 0 ; i < quant->method_count ; i++ )
    if ( quant->meth_inst[i] == inst_num ) 
      goto attach_method_num_exit;


  if ( quant->method_count >= quant->meth_inst_alloc )
  { if ( quant->meth_inst_alloc == 0 )
    { quant->meth_inst_alloc = 4;
      quant->meth_inst = (int*)mycalloc(quant->meth_inst_alloc,sizeof(int));
    }
    else
    { quant->meth_inst_alloc *= 2;
      quant->meth_inst = (int*)kb_realloc((char*)(quant->meth_inst),
         (quant->meth_inst_alloc)*sizeof(int));
    }
  }

  quant->meth_inst[quant->method_count++] = inst_num; 
  quant_flags[gm->type] |= quant->flags & (Q_ENERGY|Q_FIXED|Q_INFO|Q_CONSERVED);
  quant->flags |= (basic_gen_methods[m->gen_method].flags & TORUS_MODULO_MUNGE);

attach_method_num_exit:
  return inst_num;
} // end attach_method_num()

/*********************************************************************
*
* function: apply_method()
*
* purpose:  make a method apply to an element
*              if element id inverted and method orientable, then
*                    store method number as negative.
*              for null element, assumed to be global method of type
*/

void apply_method(
  element_id id,
  char *method_name
)
{ 
  int inst_num;

  /* search for method */
  inst_num = find_method_instance(method_name);
  if ( inst_num < 0 )
  { sprintf(errmsg, "Undefined method instance '%s' on %s %s. \n",
         method_name,typenames[id_type(id)],ELNAME(id));
    kb_error(1566, errmsg,DATAFILE_ERROR); 
    return; 
  }

/* really annoying in case of compound quantity
  if ( valid_id(id) && (m->quant == -1) )
  { sprintf(errmsg,"Method instance '%s' not attached to a quantity.\n",
          method_name);
    kb_error(1567,errmsg,WARNING);
  }
*/

  apply_method_num(id,inst_num);
} // end apply_method()


/*********************************************************************
*
* function: apply_method_num()
*
* purpose:  make a method apply to an element (by method number)
*              if element id inverted and method orientable, then
*                    store method number as negative.
*              for null element, assumed to be global method of type
*            If method of opposite sign already existing, then
*              it is deleted, due to cancellation.
*/

void apply_method_num(
  element_id id,
  int inst_num  /* method instance number */
)
{ 
  struct method_instance *m;
  struct element *e_ptr;
  int type; /* of element */
  struct gen_quant_method *gm;
  int i;

  /* search for method */
  if ( inst_num < -meth_inst_count )
     { kb_error(2178,"Internal error: Undefined method instance. \n",DATAFILE_ERROR); return; }
  if ( inst_num > meth_inst_count )
     { kb_error(2179,"Internal error: Undefined method instance. \n",DATAFILE_ERROR); return; }
  m = METH_INSTANCE(abs(inst_num));

  if ( m->flags & GLOBAL_INST )
  { /* trying to apply global method to single element */
    if ( inverted(id) )
    
    { kb_error(4571,"Cannot apply signed method/quantity to individual element.\n",DATAFILE_ERROR);
    }
    return;
  }
  gm = basic_gen_methods + m->gen_method;
  if ( valid_id(id) ) /* individual element */
  { int *instlist,maxinst;
    int meth_offset; 

    if ( inverted(id) && (gm->flags & ORIENTABLE_METHOD) )
       inst_num = -inst_num;
    type = id_type(id);
    meth_offset = get_meth_offset(type); 
    e_ptr = elptr(id);
    /* see if already there */
    instlist = (int*)((char*)e_ptr + meth_offset); 
    for ( i = 0 ; i < (int)e_ptr->method_count ; i++ )
    {  if ( instlist[i] == inst_num ) return;
       if ( instlist[i] == -inst_num )
       { /* cancels out */
         instlist[i] = instlist[--e_ptr->method_count];
         return;
       }
    } 
    /* add */ 
    maxinst = EXTRAS(type)[web.meth_attr[type]].array_spec.datacount;
    if ( (int)e_ptr->method_count >= maxinst )
    { int newc = maxinst+4;
      expand_attribute(type,web.meth_attr[type],&newc);
      e_ptr = elptr(id);  /* since things moved */
      instlist = (int*)((char*)e_ptr + meth_offset); 
    }
    instlist[e_ptr->method_count] = inst_num;
    e_ptr->method_count++;
  }
  else /* global */
  { m->flags |= GLOBAL_INST;
    if ( definition.active )
      m->flags2 |= METH_MADE_GLOBAL;
    type = gm->type;
    /* see if already there */
    for ( i = 0 ; i < global_meth_inst_count[type] ; i++ )
      if ( global_meth_inst[type][i] == inst_num )
         break;
    if ( i >= global_meth_inst_count[type] )
    { /* add it */
      if ( global_meth_inst_count[type] >= global_meth_inst_alloc[type] )
      { if ( global_meth_inst_alloc[type] == 0 )
           global_meth_inst_alloc[type] = 100;
        else global_meth_inst_alloc[type] *= 2;
        global_meth_inst[type] = (int*)kb_realloc((char*)global_meth_inst[type],
          global_meth_inst_alloc[type]*sizeof(int));
      }
      global_meth_inst[type][global_meth_inst_count[type]++] = inst_num;
    }
  }  
} // end apply_method_num()


/*********************************************************************
*
* function: unapply_method()
*
* purpose:  disable a method for an element.
*              
*/

void unapply_method(
  element_id id,
  int inst_num  /* index in method instance list */
)
{ struct element *e_ptr;
  int i;
  int type = id_type(id);
  int meth_offset = EXTRAS(type)[web.meth_attr[type]].offset;
  int *methlist = (int*)((char*)elptr(id) + meth_offset);

  if ( valid_id(id) ) /* individual element */
  { e_ptr = elptr(id);
    /* see if already there */
    for ( i = 0 ; i < (int)e_ptr->method_count ; i++ )
      if ( abs(methlist[i]) == abs(inst_num) ) 
      { /* delete */
        methlist[i] = methlist[--e_ptr->method_count];
        break;
      }
  }
} // end unapply_method()

/********************************************************************
*
* function: apply_quantity()
*
* purpose: apply quantity methods to element, if appropriate
*/

void apply_quantity(
  element_id id,
  int quantnum
)
{ struct gen_quant *g = GEN_QUANT(quantnum);
  int i;
  int count = 0;
  if ( g->flags & Q_COMPOUND )
     kb_error(2180,"Compound quantity should have individual method instances applied to elements.\n",RECOVERABLE);
  for ( i = 0 ; i < g->method_count ; i++ )
  { struct method_instance *mi = METH_INSTANCE(g->meth_inst[i]);
    struct gen_quant_method *gm = basic_gen_methods + mi->gen_method;
    if ( gm->type == id_type(id) )
    { apply_method_num(id,g->meth_inst[i]);
      count++;
    }
  }
  if ( count == 0 )
  { sprintf(errmsg,"Quantity '%s' has no methods applying to this type element.\n",
         g->name);
     kb_error(1569,errmsg, WARNING);
  }
} // end apply_quantity()


/********************************************************************
*
* function: unapply_quantity()
*
* purpose: disable quantity methods to element, if appropriate
*/

void unapply_quantity(
  element_id id,
  int quantnum
)
{ struct gen_quant *g = GEN_QUANT(quantnum);
  int i;
  for ( i = 0 ; i < g->method_count ; i++ )
    { struct method_instance *mi = METH_INSTANCE(g->meth_inst[i]);
      struct gen_quant_method *gm = basic_gen_methods + mi->gen_method;
      if ( gm->type == id_type(id) )
         { unapply_method(id,g->meth_inst[i]);
         }
    }
} // end unapply_quantity()

/*************************************************************************
*
*  function: q_info_init()
*
*  purpose: allocates q_info arrays
*
*/

void q_info_init(
  struct qinfo *q_info,
  int mode /* METHOD_VALUE, METHOD_GRADIENT, or METHOD_HESSIAN */
)
{ int m,i;
  int maxgauss = (gauss1D_num > gauss2D_num) ? gauss1D_num : gauss2D_num;

  if ( q_info->xx )
    q_info_free(q_info);

  if ( web.dimension >= SOAPFILM )
  {
  if ( gauss_lagrange[web.dimension][web.gauss2D_order].gnumpts > maxgauss )
    maxgauss = gauss_lagrange[web.dimension][web.gauss2D_order].gnumpts; 
  if ( gauss_lagrange[web.dimension-1][web.gauss1D_order].gnumpts > maxgauss )
    maxgauss = gauss_lagrange[web.dimension-1][web.gauss1D_order].gnumpts; 
  }
  else 
  if ( gauss_lagrange[web.dimension][web.gauss1D_order].gnumpts > maxgauss )
    maxgauss = gauss_lagrange[web.dimension][web.gauss1D_order].gnumpts; 

  if ( web.skel[FACET].ctrlpts > MAXVCOUNT )
     kb_error(1570,"Vertices in facet exceed MAXVCOUNT.\n",RECOVERABLE);


  memset((char*)q_info,0,sizeof(struct qinfo));
  /* set up matrices in qinfo with lots of room */
  q_info->xx = dmatrix(0,MAXVCOUNT,0,SDIM);
  if ( web.torus_flag )
  { q_info->u = dmatrix(0,MAXVCOUNT,0,SDIM);
     if ( (mode == METHOD_GRADIENT) || (mode == METHOD_HESSIAN) )
        q_info->ugrad = dmatrix(0,MAXVCOUNT,0,SDIM);
     if ( mode == METHOD_HESSIAN )
        q_info->uhess = dmatrix4(MAXVCOUNT,MAXVCOUNT,SDIM,SDIM);
  }
  q_info->sides = dmatrix3(maxgauss,MAXVCOUNT,SDIM);
  if ( web.modeltype == LINEAR )
     for ( m = 1 ; m < maxgauss ; m++ )
        q_info->sides[m] = q_info->sides[0];  /* since all the same */
  q_info->ss = dmatrix(0,2*SDIM,0,2*SDIM);
  if ( (mode == METHOD_GRADIENT) || (mode == METHOD_HESSIAN) )
     q_info->grad = dmatrix(0,MAXVCOUNT,0,SDIM);
  q_info->gauss_pt = dmatrix(0,maxgauss,0,2*SDIM); /* extra for point number */
  if ( web.torus_flag && (web.representation == SOAPFILM) )
  { /* allocate some working space for facet_volume method */
    int ectrl = web.lagrange_order + 1;
    q_info->uu[0] = (REAL **)mycalloc(ectrl*3,sizeof(REAL*));
    q_info->uu[1] = q_info->uu[0]+ectrl; q_info->uu[2] = q_info->uu[1]+ectrl;
    if ( (mode == METHOD_GRADIENT) || (mode == METHOD_HESSIAN) )
    { q_info->uugrad[0] = (REAL **)mycalloc(ectrl*3,sizeof(REAL*));
      q_info->uugrad[1] = q_info->uugrad[0]+ectrl; 
      q_info->uugrad[2] = q_info->uugrad[1]+ectrl;
    }
    if ( mode == METHOD_HESSIAN )
    { q_info->uuhess[0] = (REAL ****)mycalloc(ectrl*3,sizeof(REAL***));
      q_info->uuhess[1] = q_info->uuhess[0]+ectrl; 
      q_info->uuhess[2] = q_info->uuhess[1]+ectrl;
      q_info->uuhess[0][0] = (REAL***)mycalloc(3*ectrl*ectrl,sizeof(REAL**));
      for ( i = 0 ; i < 3 ; i++ )
        for ( m = 0 ; m < ectrl ; m++ )
           q_info->uuhess[i][m] = q_info->uuhess[0][0] + i*ectrl*ectrl + m*ectrl;
    }
  }     
} // end q_info_init()

/***********************************************************************
*
* function: q_info_free()
*
* purpose: deallocate all memory allocated to q_info structure.
*
*/

void q_info_free(struct qinfo *q_info)
{
  free_matrix(q_info->xx);
  free_matrix3(q_info->sides);
  free_matrix(q_info->ss);
  free_matrix(q_info->grad);
  free_matrix(q_info->gauss_pt);
  if ( q_info->uu[0] ) 
  { myfree((char*)q_info->uu[0]);
    myfree((char*)q_info->uugrad[0]);
  }
  if ( q_info->uuhess[0] )
  { myfree((char*)q_info->uuhess[0][0]);
    myfree((char*)q_info->uuhess[0]);
  }
  if ( q_info->u )
  { free_matrix(q_info->u);
    free_matrix(q_info->ugrad);
    free_matrix4(q_info->uhess);
  }
  memset(q_info,0,sizeof(struct qinfo));
} // end q_info_free()

/***************************************************************************
*
* function: free_attr_info()
*
* purpose: deallocate the q_info structures for evaluating attributes. They 
*          are allocated again for the current model when needed.
*/
static void free_attr_info(struct thread_data *td)
{ int i;
  for ( i = 0 ; i < ATTR_DEPTH_MAX ; i++ )
    if ( td->attr_info[i].xx )
      q_info_free(&td->attr_info[i]);
  td->attr_depth = 0;
} // end free_attr_info()

/***************************************************************************
*
* function: attr_info_start()
*
* purpose: Get a q_info structure for evaluating a quantity on one element. 
*          It is not the one of calc_quants() etc., since the evaluation may 
*          be for a method that is using that one. Each start must have an 
*          attr_info_end(), except that kb_error() ends all.
*/
static struct qinfo *attr_info_start(void)
{ struct thread_data *td = GET_THREAD_DATA;
  struct qinfo *q_info;

  if ( td->attr_depth >= ATTR_DEPTH_MAX )
    kb_error(6103,
       "Quantity methods nested too deep. Does one use its own value?\n",
         RECOVERABLE);
  q_info = &td->attr_info[td->attr_depth++];
  if ( q_info->xx == NULL )
    q_info_init(q_info,METHOD_GRADIENT);
  return q_info;
} // end attr_info_start()

static void attr_info_end(void)
{ GET_THREAD_DATA->attr_depth--;
} // end attr_info_end()

/***************************************************************************
*
* function: setup_q_info()
*
* purpose: allocate q_info arrays in each thread. Run from main thread.
*          Do after each model change.
*
*/
void setup_q_info(void)
{ struct qinfo *q_info;

  // Main thread
  q_info = &(default_thread_data.q_info);
  q_info_init(q_info,METHOD_HESSIAN);
  free_attr_info(&default_thread_data);
  
  // Worker threads
  if ( threadflag )
  { int i;
    for ( i = 0 ; i < nprocs ; i++ )
    { q_info = &(thread_data_ptrs[i]->q_info);
      if ( q_info->xx )
        q_info_free(q_info);
      q_info_init(q_info,METHOD_HESSIAN);
      free_attr_info(thread_data_ptrs[i]);
    }
  }
   
  // Graphics thread thread, for "show" evaluation
  q_info = &(glutgraph_thread_data.q_info);
  q_info_init(q_info,METHOD_VALUE);
  free_attr_info(&glutgraph_thread_data);

} // end setup_q_info()

/***************************************************************************
*
* function: free_all_q_info()
*
* purpose: Zero out q_info structures; do when freeing my heap.
*
*/
void free_all_q_info(void)
{ struct qinfo *q_info;

  // Main thread
  q_info = &(default_thread_data.q_info);
  memset(q_info,0,sizeof(struct qinfo));
  memset(default_thread_data.attr_info,0,sizeof(default_thread_data.attr_info));
  
  // Worker threads
  if ( threadflag )
  { int i;
    for ( i = 0 ; i < nprocs ; i++ )
    { q_info = &(thread_data_ptrs[i]->q_info);
      memset(q_info,0,sizeof(struct qinfo));
      memset(thread_data_ptrs[i]->attr_info,0,
                              sizeof(thread_data_ptrs[i]->attr_info));
    }
  }
  
  // Graphics thread
  q_info = &(glutgraph_thread_data.q_info);
  memset(q_info,0,sizeof(struct qinfo));
  memset(glutgraph_thread_data.attr_info,0,
                            sizeof(glutgraph_thread_data.attr_info));

} // end setup_q_info()

/***************************************************************************
*
* function: global_meth_needs()
*
* purpose: find set of q_info needs for active methods. To be called
*    by quantity calc functions after inspecting quantities.
*/
int global_meth_needs(int type)
{ int k;
  int needs = 0;
 
  for ( k = 0 ; k < global_meth_inst_count[type]; k++ )
  { int mi = global_meth_inst[type][k];
    if ( (METH_INSTANCE(mi)->flags & Q_DOTHIS) 
                  && (METH_INSTANCE(mi)->type == type) )
       needs |= basic_gen_methods[METH_INSTANCE(mi)->gen_method].flags;
  }
  return needs;
} // end global_meth_needs()

#ifdef KSR

__shared pthread_mutex_t ksrlock;
int team_id = -1;

int ksr_counter;
int m_next()
{ int val;
  M_LOCK(&ksr_counter); 
  val = ksr_counter++;
  M_UNLOCK(&ksr_counter);  
  return val;
}

void m_fork(func,type,mode)  
void (*func)();
int type;
int mode;
{ if ( team_id == -1 ) 
     { team_id = pr_create_team(NUMPROCS);
       pthread_mutex_init(&ksrlock,pthread_mutexattr_default);
     }
  ksr_counter = 0;
  pr_pcall(team_id,func,copyargs(type,mode));
}
#endif

int *v_procnum; /* processors for vertex, index by ord */
#if defined(SHARED_MEMORY)

/************************************************************************
*
* function: make_el_list()
*
* purpose: make element list for processes to step through.
*
* algorithm: sort in top dimension coordinate
*/

long el_list_timestamp[NUMELEMENTS] = { -1,-1,-1,-1,-1 };
  /* to see if need remake list */

int vertex_comp(
  vertex_id *a,
  vertex_id *b
)
{ REAL xa = get_coord(*a)[SDIM-1];
  REAL xb = get_coord(*b)[SDIM-1];
  if ( xa < xb ) return -1;
  if ( xa > xb ) return 1;
  return 0;
} // end vertex_comp()

int edge_comp(
  edge_id *a,
  edge_id *b
)
{ REAL xa = get_coord(get_edge_tailv(*a))[SDIM-1];
  REAL xb = get_coord(get_edge_tailv(*b))[SDIM-1];
  if ( xa < xb ) return -1;
  if ( xa > xb ) return 1;
  return 0;
} // end edge_comp()

int facet_comp(
  facet_id *a,
  facet_id *b
)
{ REAL xa,xb;
  if ( web.representation == SIMPLEX )
  { xa = get_coord(get_facet_vertices(*a)[0])[SDIM-1];
    xb = get_coord(get_facet_vertices(*b)[0])[SDIM-1];
  }
  else
  { xa = get_coord(get_fe_tailv(get_facet_fe(*a)))[SDIM-1];
    xb = get_coord(get_fe_tailv(get_facet_fe(*b)))[SDIM-1];
  }
  if ( xa < xb ) return -1;
  if ( xa > xb ) return 1;
  return 0;
} // end facet_comp()

void make_el_list(int type  /* element type */ )
{ element_id id,*tlist; 
  int pnum,i,bin,end,start;
  if ( el_list[type] ) myfree((char*)el_list[type]);
  tlist = el_list[type] = (element_id*)mycalloc(web.skel[type].count,
                                                     sizeof(element_id));
  FOR_ALL_ELEMENTS(type,id)
     *(tlist++) = id;

  switch(type)
  { case VERTEX: 
       qsort((char*)(el_list[type]),web.skel[type].count,
       sizeof(element_id), FCAST vertex_comp); 

       /* assign processor numbers */
       if ( v_procnum ) myfree((char*)v_procnum);
       v_procnum = (int*)mycalloc(web.skel[VERTEX].max_ord+1,sizeof(int));
       bin = (web.skel[type].count + nprocs - 1)/nprocs;
       for ( pnum = 0 ; pnum < nprocs ; pnum++ )
       { start = pnum*bin;
         end = start + bin;
         if ( end > web.skel[type].count ) end = web.skel[type].count;
         for ( i = start ; i < end ; i++ )
            v_procnum[loc_ordinal(el_list[VERTEX][i])] = pnum;
       }
       break;

    case EDGE: 
       qsort((char*)(el_list[type]),web.skel[type].count,
       sizeof(element_id), FCAST edge_comp); 
       break;

    case FACET: 
       qsort((char*)(el_list[type]),web.skel[type].count,
       sizeof(element_id), FCAST facet_comp); 
       break;
  }

  el_list_timestamp[type] = top_timestamp;
} // end make_el_list()

/***********************************************************************
*
*  function: add_total_area()
*
*  purpose:  For methods to add to web.total_area.  With several threads,
*            each has its own sum, combined by the caller of the threads.
*            Does nothing while evaluating an attribute of one element, since
*            that is not part of a sum over all elements.
*/
void add_total_area(REAL value)
{
  if ( GET_THREAD_DATA->attr_depth > 0 ) return;
#ifdef SHARED_MEMORY
  if ( nprocs > 1 ) 
    proc_total_area[GET_THREAD_ID] += value;
  else
#endif
  binary_tree_add(web.total_area_addends,value);
} // end add_total_area()

/***********************************************************************
*
*  function: add_euclidean_area()
*
*  purpose: Add to the total without the metric, for conformal metrics.
*           The sums of threads are combined by finish_threads().
*/
void add_euclidean_area(REAL value)
{
  if ( GET_THREAD_DATA->attr_depth > 0 ) return;
#ifdef THREADS
  if ( threadflag )
    GET_THREAD_DATA->euclidean_area += value;
  else
#endif
  euclidean_area += value;
} // end add_euclidean_area()

/***********************************************************************
*
*  function: multi_calc_quants()
*
*  purpose:  calculate all values of quantities in parallel.
*                This function called in parallel from calc_quants().
*                m_next used to parcel out elements to processors.
*
*/

void multi_calc_quants(int type /* element type */)
{
  int k;
  struct element *e_ptr;
  struct gen_quant_method *gm;
  int mi;
  REAL val;
  struct qinfo *q_info = &(GET_THREAD_DATA->q_info);  /* data passing structure */
  int meth_offset = EXTRAS(type)[web.meth_attr[type]].offset; 
  int me = GET_THREAD_ID;  /* which process I am */
  int global_needs;

PROF_START(multi_calc_quants)

  global_needs = global_meth_needs(type);

  THREAD_FOR_ALL_NEW(type,   /* following block is macro argument! */
  { int setup_flag = 0;
    int needs;  /* particular setup needs for current mode */
   
    q_info->id = *idptr;
    e_ptr = elptr(q_info->id);
    /* get setup flags */
    needs = global_needs;
    for ( k = 0 ; k < e_ptr->method_count ; k++ )
    { int mm;
      mm = ((int*)((char*)e_ptr+meth_offset))[k];
      mi = abs(mm);
      if ( (METH_INSTANCE(mi)->flags & Q_DOTHIS) 
             && (METH_INSTANCE(mi)->type == type) )
        needs |= basic_gen_methods[METH_INSTANCE(mi)->gen_method].flags;
    }

    for ( k = 0 ; k < global_meth_inst_count[type]; k++ )
    { mi = global_meth_inst[type][k];
      if ( (METH_INSTANCE(mi)->flags & Q_DOTHIS) 
                  && (METH_INSTANCE(mi)->type == type) )
      { 
        if ( !setup_flag ) 
        { (*q_setup[type])(NULL,q_info,needs); setup_flag = 1; }
        q_info->method = mi;
        gm = basic_gen_methods + METH_INSTANCE(mi)->gen_method;
        val = (*gm->value)(q_info);
        if ( METH_INSTANCE(mi)->flags & ELEMENT_MODULUS_FLAG )
            val *= *(REAL*)get_extra(q_info->id,METH_INSTANCE(mi)->elmodulus);
        METH_INSTANCE(mi)->procvalue[me] += val;
        METH_INSTANCE(mi)->procabstotal[me] += fabs(val);
      }
    }
    for ( k = 0 ; k < e_ptr->method_count ; k++ )
    { int mm;
      mm = ((int*)((char*)e_ptr+meth_offset))[k];
      q_info->method = mi = abs(mm);
      if ( (METH_INSTANCE(mi)->flags & Q_DOTHIS) 
             && (METH_INSTANCE(mi)->type == type) )
      {
        if ( !setup_flag )  
        { (*q_setup[type])(NULL,q_info,needs); setup_flag = 1; }
        gm = basic_gen_methods + METH_INSTANCE(mi)->gen_method;
        val = (*gm->value)(q_info);
        if ( METH_INSTANCE(mi)->flags & ELEMENT_MODULUS_FLAG )
            val *= *(REAL*)get_extra(q_info->id,METH_INSTANCE(mi)->elmodulus);
        METH_INSTANCE(mi)->procvalue[me] += (mm < 0 ) ? -val : val;
        METH_INSTANCE(mi)->procabstotal[me] += fabs(val);
      }
    }
  }
) /* end THREAD_FOR_ALL_NEW macro */

PROF_FINISH(multi_calc_quants)
/*
  if ( verbose_flag )
  { PROF_PRINT(multi_calc_quants)
  }
*/
} // end multi_calc_quants()
#endif

/***********************************************************************
*
*  function: calc_quants()
*
*  purpose:  calculate all values of quantities.
*                Info passed to methods in global structure
*
*/

REAL calc_quants(int mode  /* energy, constraint, and/or info flag bits */)
{ int k,j;
  struct element *e_ptr;
  struct gen_quant *q = NULL;
  int type; /* element type */
  struct method_instance * mi;
  struct gen_quant_method *gm;
  REAL energy = 0.0;
  struct qinfo *q_info = &(GET_THREAD_DATA->q_info);  /* data passing structure */
  int todo = 0; /* whether any to do */
  int global_needs;
#ifdef PROFILING_ENABLED
  __int64 value_elapsed_time;
#endif

  PROF_START(calc_quants);

  if ( calc_quant_flag ) return 0.0;
  calc_quant_flag = 1; /* so no recursive evaluation */

  if ( q_info->xx == NULL )
    q_info_init(q_info,METHOD_VALUE);

  /* method initialization */
  pairs_start();
  for ( type = 0 ; type < NUMELEMENTS ; type++ ) quant_flags[type] = 0;
  for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
  { mi = METH_INSTANCE(k); /* since some init may move things */
    if ( mi->flags & Q_DELETED ) continue;
    gm = basic_gen_methods + mi->gen_method;
    mi->flags |= Q_DOTHIS;
    for ( j = 0 ; j < MMAXQUANTS ; j++ )
    { if ( mi->quants[j] == -1 )
        continue;
      q = GEN_QUANT(mi->quants[j]);
      if ( (!(mi->flags&Q_COMPOUND) &&  
                   ((q->modulus == 0.0) || !(q->flags & mode)))
          || (mi->modulus == 0.0) /* || (mi->timestamp == global_timestamp) */ )
      { mi->flags &= ~Q_DOTHIS;
        if ( q->flags & mode ) 
           mi->timestamp = global_timestamp;
      }
      else
      { int kk;
	    mi->flags |= Q_DOTHIS;
        mi->newvalue = 0.0;
        for ( kk = 0 ; kk < MAXADDENDS ; kk++ ) 
           mi->value_addends[kk] = 0.0;
        mi->abstotal = 0.0;
        mi->timestamp = global_timestamp;
        quant_flags[basic_gen_methods[mi->gen_method].type] |= mode;
        method_init(gm,METHOD_VALUE,mi);
        todo = 1;
        break;
      }
    }
  }

  if ( !todo ) goto add_to_quantities;

  for ( type = VERTEX ; type <= BODY ; type++ )
  if ( quant_flags[type] & mode )
  { int meth_offset = get_meth_offset(type); 
#if defined(SHARED_MEMORY)
    if ( (nprocs > 1) || threadflag ) 
    { int i;
      if ( el_list_timestamp[VERTEX] < top_timestamp )
         make_el_list(VERTEX);  /* need for force */
      if ( el_list_timestamp[type] < top_timestamp )
         make_el_list(type);
      for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
      { mi = METH_INSTANCE(k); 
        if ( mi->flags & Q_DELETED ) continue;
        if ( mi->flags & Q_DOTHIS )
          for ( i = 0 ; i < nprocs ; i++ )
          {  mi->procvalue[i] = 0.0;
             mi->procabstotal[i] = 0.0;
          }
      }
      for ( i = 0 ; i < nprocs ; i++ ) proc_total_area[i] = 0.0;
#ifdef SGI_MULTI
      if ( mpflag == M_INACTIVE ) m_rele_procs();  /* resume parked procs */
      mpflag = M_ACTIVE;
      m_fork(multi_calc_quants,type,mode);
      m_park_procs();
      mpflag = M_INACTIVE; 
#endif
#ifdef THREADS
      m_type = type;
      thread_launch(TH_MULTI_CALC_QUANT,type);
#endif

      /* sum separate process values */
      for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
      { mi = METH_INSTANCE(k); 
        if ( mi->flags & Q_DELETED ) continue;
        if ( mi->flags & Q_DOTHIS )
          for ( i = 0 ; i < nprocs ; i++ )
          { mi->newvalue += mi->procvalue[i];
            mi->abstotal += mi->procabstotal[i];
          }
      }
      for ( i = 0 ; i < nprocs ; i++ )
         binary_tree_add(web.total_area_addends,proc_total_area[i]);
    }
    else
#endif
  {
    global_needs = global_meth_needs(type);
    FOR_ALL_ELEMENTS(type,q_info->id)
    { int setup_flag = 0;
      REAL value;
      int needs;
      e_ptr = elptr(q_info->id);
      /* get setup flags */
      needs = global_needs;
      for ( k = 0 ; k < e_ptr->method_count ; k++ )
      { int mm;
        mm = ((int*)((char*)e_ptr+meth_offset))[k];
        mi = METH_INSTANCE(abs(mm));
        if ( (mi->flags & Q_DOTHIS) && (mi->type == type) )
          needs |= basic_gen_methods[mi->gen_method].flags;
      }
      for ( k = 0 ; k < global_meth_inst_count[type] ; k++ )
      { int m =  global_meth_inst[type][k];
        mi = METH_INSTANCE(m);
        if ( (mi->flags & Q_DOTHIS) && (mi->type == type) )
        { q_info->method = m;
          PROF_START(element_setup);
          if ( !setup_flag ) 
          { (*q_setup[type])(NULL,q_info,needs); setup_flag = 1; }
          PROF_FINISH(element_setup);
          mi = METH_INSTANCE(m);  /* may have changed */
          METHOD_PROFILING_START(mi,value);
          gm = basic_gen_methods + mi->gen_method;
          value = (*gm->value)(q_info);
           if ( mi->flags & ELEMENT_MODULUS_FLAG )
            value *= *(REAL*)get_extra(q_info->id,mi->elmodulus);
          binary_tree_add(mi->value_addends,value);
          mi->abstotal += fabs(value);
          METHOD_PROFILING_END(mi,value);
        }
     }
      for ( k = 0 ; k < (int)e_ptr->method_count ; k++ )
      { int m,mm;
        mm = ((int*)((char*)e_ptr+meth_offset))[k];
        m = abs(mm);
        q_info->method = m;
        mi = METH_INSTANCE(m);
        if ( (mi->flags & Q_DOTHIS) && (mi->type == type) )
        { gm = basic_gen_methods + mi->gen_method;
          PROF_START(element_setup);
          if ( !setup_flag ) 
          { (*q_setup[type])(NULL,q_info,needs); setup_flag = 1; }
          PROF_FINISH(element_setup);
          mi = METH_INSTANCE(m);
          METHOD_PROFILING_START(mi,value);
          value =  (*gm->value)(q_info);
           if ( mi->flags & ELEMENT_MODULUS_FLAG )
            value *= *(REAL*)get_extra(q_info->id,mi->elmodulus);
          if (mm < 0) value = -value;
          binary_tree_add(mi->value_addends,value);
          mi->abstotal += fabs(value);
          METHOD_PROFILING_END(mi,value);
       }
      }
    }
  }
 }


  /* finish off binary tree addition */
  for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
  { int kk;
    mi = METH_INSTANCE(k);
    if ( mi->flags & Q_DELETED ) continue;
    if ( mi->flags & Q_DOTHIS )
      for ( kk = 0 ; kk < MAXADDENDS ; kk++ )
        mi->newvalue += mi->value_addends[kk];
  }

  add_to_quantities:
  for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
  { mi = METH_INSTANCE(k);
    if ( mi->flags & Q_DELETED ) continue;
    if ( mi->flags & Q_DOTHIS )
      mi->value = mi->modulus*mi->newvalue;
    else if ( mi->modulus == 0.0 )  /* was not evaluated */
      mi->value = mi->abstotal = 0.0;
  }

  /* combine methods to quantities */
  for ( k = 0 ; k < gen_quant_count ; k++ )
  { q = GEN_QUANT(k);
    if ( q->flags & Q_DELETED ) continue;
    if ( q->flags & mode ) 
    { 
      #ifdef MPI_EVOLVER
      q->value = 0.0;
      #else
      q->value = q->volconst;
      #endif
      q->abstotal = 0.0;
      q->timestamp = global_timestamp;
    }
  }
  for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
  { mi = METH_INSTANCE(k);
    if ( mi->flags & Q_DELETED ) continue;
    for ( j = 0 ; j < MMAXQUANTS ; j++ )
    {
      if ( mi->quants[j] < 0 ) continue;
      q = GEN_QUANT(mi->quants[j]);
      if ( q->flags & mode )
      { q->value += mi->value;
        q->abstotal += mi->abstotal;
      }
    }
  }
  
  for ( k = compound_quant_list_head ; k >= 0 ; k = q->next_compound )
  { q = GEN_QUANT(k);
    if ( (q->flags & mode) && ( q->flags & Q_COMPOUND ) && ( q->modulus != 0.0 ) )
    {  q->value = eval(&q->expr,NULL,NULLID,NULL);
       q->abstotal = 1.0;  /* best I can think of for the moment */
    }
  }
  
  /* set up body volumes */
  if ( (mode & Q_FIXED) && web.torus_flag )
  { /* munge fixed volumes modulo torus volume */
    for ( k = 0 ; k < gen_quant_count ; k++ )
    { q = GEN_QUANT(k);
      if ( q->flags & Q_DELETED ) continue;
      if ( (q->flags & Q_FIXED) && (q->flags & TORUS_MODULO_MUNGE) ) 
          q->value -= web.torusv*
                  (int)(0.5+(q->value - q->target)/(q->modulus*web.torusv));
    }
  }
  if ( everything_quantities_flag )
  { body_id b_id;
    FOR_ALL_BODIES(b_id)
    { q = GEN_QUANT(get_body_volquant(b_id));
      if ( q->flags & mode )
         set_body_volume(b_id,q->value,SETSTAMP);
    }
  }
  
  /* multiply by quantity modulus */
  for ( k = 0 ; k < gen_quant_count ; k++ )
  { q = GEN_QUANT(k);
    if ( q->flags & Q_DELETED ) continue;
    if ( q->flags & mode ) 
    {     
      q->value *= q->modulus;    
      q->abstotal *= fabs(q->modulus);
      q->timestamp = global_timestamp;
    }
  }

  /* add to total energy, if needed */
  if ( mode & Q_ENERGY )
  {
     for ( k = 0 ; k < gen_quant_count ; k++ )
     { q = GEN_QUANT(k);
       if ( q->flags & Q_ENERGY ) 
          energy += q->value;
     }
  }

  

  /* take care of any cleanup */
  for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
  { mi = METH_INSTANCE(k); /* since some init may move things */
    if ( mi->flags & Q_DELETED ) continue;
    gm = basic_gen_methods + mi->gen_method;
    if ( gm->cleanup && mi->flags & Q_DOTHIS ) gm->cleanup();
  }

  calc_quant_flag = 0;

  PROF_FINISH(calc_quants)

  return energy;
} /* end calc_quants() */ 

/********************************************************************
*
* function: quantity_attribute()
*
* purpose: calculate quantity for one element
*          Warning: does not do own initialization!
*          Uses any initialization left over from calc_quants().
*/

REAL quantity_attribute(
  element_id id,
  int qnum  /* number of quantity */
)
{
  int k;
  struct element *e_ptr;
  struct gen_quant *q;
  int type = id_type(id); /* element type */
  struct method_instance *mi;
  struct gen_quant_method *gm;
  REAL retval = 0.0,value;
  struct qinfo *q_info = attr_info_start();  /* data passing structure */
  int meth_offset = EXTRAS(type)[web.meth_attr[type]].offset;
  int *methlist = (int*)((char*)elptr(id) + meth_offset);
  int needs = 0;
    
  q_info->id = id;
  e_ptr = elptr(q_info->id);
  (*q_setup[type])(NULL,q_info,needs);
  for ( k = 0 ; k < global_meth_inst_count[type] ; k++ )
  { int j;
    mi = METH_INSTANCE(global_meth_inst[type][k]);
    if ( mi->flags & Q_DELETED ) continue;
    for ( j = 0 ; j < MMAXQUANTS ; j++ )
      if ( mi->quants[j] == qnum )
        break;
    if ( j == MMAXQUANTS ) continue;
    if ( mi->type != type ) continue;
    q =  GEN_QUANT(qnum);
    q_info->method = global_meth_inst[type][k];
    gm = basic_gen_methods + mi->gen_method;
    pairs_attribute_start(gm);
    if ( (gm->flags & ALL_NEEDS) & ~needs )
    { needs |= gm->flags; (*q_setup[type])(NULL,q_info,needs); }
    value = q->modulus*mi->modulus*(*gm->value)(q_info);
    if ( mi->flags & ELEMENT_MODULUS_FLAG )
       value *= *(REAL*)get_extra(q_info->id,mi->elmodulus);
    retval += value;
  }
  for ( k = 0 ; k < (int)e_ptr->method_count ; k++ )
  { int mm = methlist[k];
    int m = abs(mm);
    int j;
    q_info->method =  m;
    mi = METH_INSTANCE(m);
    for ( j = 0 ; j < MMAXQUANTS ; j++ )
      if ( mi->quants[j] == qnum )
        break;
    if ( j == MMAXQUANTS ) continue;
    if ( mi->type != type ) continue;
    q =  GEN_QUANT(qnum);
    gm = basic_gen_methods + mi->gen_method;
    pairs_attribute_start(gm);
    if ( (gm->flags & ALL_NEEDS) & ~needs )
    { needs |= gm->flags; (*q_setup[type])(NULL,q_info,needs); }
    value = q->modulus*mi->modulus*(*gm->value)(q_info);
    if ( mi->flags & ELEMENT_MODULUS_FLAG )
       value *= *(REAL*)get_extra(q_info->id,mi->elmodulus);
    if ( mm < 0 ) retval -= value;
    else  retval += value;
  }

  attr_info_end();
  return retval;
} // end quantity_attribute()


/********************************************************************
*
* function: instance_attribute()
*
* purpose: calculate method instance for one element
*             Warning: does not do own initialization!
*             Uses any initialization left over from calc_quants().
*/

REAL instance_attribute(
  element_id id,
  int qnum  /* number of instance */
)
{
  int k;
  struct element *e_ptr;
  int type = id_type(id); /* element type */
  struct method_instance *mi=NULL;
  struct gen_quant_method *gm;
  REAL retval = 0.0;
  struct qinfo *q_info = attr_info_start();  /* data passing structure */
  int meth_offset = EXTRAS(type)[web.meth_attr[type]].offset;
  int *methlist = (int*)((char*)elptr(id) + meth_offset);
  int needs = 0;

  q_info->id = id;
  e_ptr = elptr(q_info->id);
  (*q_setup[type])(NULL,q_info,needs);
  for ( k = 0 ; k < global_meth_inst_count[type] ; k++ )
  { if ( qnum != global_meth_inst[type][k] ) continue;
    mi = METH_INSTANCE(global_meth_inst[type][k]);
    if ( mi->type != type ) continue;
    q_info->method = global_meth_inst[type][k];
    gm = basic_gen_methods + mi->gen_method;
    pairs_attribute_start(gm);
    if ( (gm->flags & ALL_NEEDS) & ~needs )
    { needs |= gm->flags; (*q_setup[type])(NULL,q_info,needs); }
    retval += mi->modulus*(*gm->value)(q_info);
    break;
  }
  for ( k = 0 ; k < (int)e_ptr->method_count ; k++ )
  { int mm = methlist[k];
    int m = abs(mm);
    if ( qnum != m ) continue;
    mi = METH_INSTANCE(m);
    q_info->method = m;
    if ( mi->type != type ) continue;
    gm = basic_gen_methods + mi->gen_method;
    pairs_attribute_start(gm);
    if ( (gm->flags & ALL_NEEDS) & ~needs )
    { needs |= gm->flags; (*q_setup[type])(NULL,q_info,needs); }
    if ( mm < 0 ) retval -=  mi->modulus*(*gm->value)(q_info);
    else retval +=  mi->modulus*(*gm->value)(q_info);
    break;
  } 
  if ( mi && (mi->flags & ELEMENT_MODULUS_FLAG) )
       retval *= *(REAL*)get_extra(id,METH_INSTANCE(qnum)->elmodulus);

  attr_info_end();
  return retval;
} // end instance_attribute()

#if defined(SHARED_MEMORY)
/* SGI multiple processor stuff */

/***********************************************************************
*
*  function: m_apply_grad()
*
*  purpose:  Add to force or constraint gradient at a vertex. Only the 
*            thread that owns the vertex may do this.
*/
static void m_apply_grad(
  vertex_id v,
  int qnum,   /* constrained quantity, or -1 for force */
  REAL *grad,
  REAL c      /* coefficient */
)
{ if ( qnum < 0 )
    vector_add_smul(get_force(v),grad,c,SDIM);
  else
  { struct gen_quant *q = GEN_QUANT(qnum);
    volgrad *vgptr = get_bv_new_vgrad(q->fixnum,v);
    vgptr->bb_id = q->b_id;
    vgptr->qnum = qnum;
    vector_add_smul(vgptr->grad,grad,c,SDIM);
  }
} // end m_apply_grad()

/***********************************************************************
*
*  function: m_add_grad()
*
*  purpose:  Add to force or constraint gradient at a vertex, or if it 
*            belongs to another thread, save for m_fix_grads().
*/
static void m_add_grad(
  int me,     /* which thread this is */
  vertex_id v,
  int qnum,   /* constrained quantity, or -1 for force */
  REAL *grad,
  REAL c      /* coefficient */
)
{ int procnum = v_procnum[loc_ordinal(v)]; 
  if ( procnum == me )
    m_apply_grad(v,qnum,grad,c);
  else 
  { int j;
    int newp = ptop[me]++;
    struct procforce *pf;
    if ( newp >= pmax[me] )
    { pbase[me] = (struct procforce *)kb_realloc(
          (char*)(pbase[me]),2*pmax[me]*sizeof(struct procforce));
      pmax[me] = 2*pmax[me];
    }
    pf = pbase[me] + newp;
    pf->v_id = v;
    pf->qnum = qnum;
    pf->next = phead[procnum][me];
    phead[procnum][me] = newp;
    for ( j = 0 ; j < SDIM ; j++ )
      pf->f[j] = c*grad[j];
  }
} // end m_add_grad()

/***********************************************************************
*
*  function: m_calc_quant_grads()
*
*  purpose:  calculate gradients of quantities
*            Called by calc_quant_grads()
*
*/

void m_calc_quant_grads(int type /* element type */)
{ int i,j;
  struct element *e_ptr;
  int flag;  /* 0 if doing global quantities, 1 for local */
  vertex_id v;
  struct gen_quant_method *gm;
  struct method_instance  *mi;
  REAL val;
  int inum;
  struct qinfo *q_info = &(GET_THREAD_DATA->q_info);  /* data passing structure */
  int meth_offset = get_meth_offset(type); 
  int me = GET_THREAD_ID;
  int global_needs;


  if ( q_info->grad == NULL )
    q_info_init(q_info,METHOD_GRADIENT);


  global_needs = global_meth_needs(type);

  THREAD_FOR_ALL_NEW(type,  /* following block is macro argument! */
  { int k;
    int setup_flag = 0;
    int needs;

    q_info->id = *idptr;
    e_ptr = elptr(q_info->id);

    /* get setup flags */
    needs = global_needs;
    for ( k = 0 ; k < e_ptr->method_count ; k++ )
    { int mm;
      mm = ((int*)((char*)e_ptr+meth_offset))[k];
      mi = METH_INSTANCE(abs(mm));
      if ( (mi->flags & Q_DOTHIS) && (mi->type == type) )
        needs |= basic_gen_methods[mi->gen_method].flags;
    }

    inum = global_meth_inst_count[type];
    for ( flag = 0 ; flag < 2 ; flag++,inum = e_ptr->method_count,k=0 )
     for ( k = 0 ; k < inum ; k++ )
     { int mm;
       int sign = 1;
       if ( flag ) 
       { mm = ((int*)((char*)e_ptr+meth_offset))[k];
         q_info->method = abs(mm);
         if ( mm < 0 ) sign = -1;
       }
       else  q_info->method = global_meth_inst[type][k];
       mi = METH_INSTANCE(q_info->method);

       if ( (mi->flags & Q_DOTHIS) && (mi->type == type) )
       { int m;
         REAL *p;
         REAL **pp;
         gm = basic_gen_methods + mi->gen_method;
         if ( !setup_flag ) 
         { (*q_setup[type])(NULL,q_info,needs); setup_flag = 1; }
         for ( i = 0, pp = q_info->grad ; i < q_info->vcount ; i++,pp++ )
           for ( j = 0, p = *pp ; j < SDIM ; j++,p++ ) *p = 0.0;
         val = (*gm->gradient)(q_info);
         mi = METH_INSTANCE(q_info->method);
         if ( mi->flags & ELEMENT_MODULUS_FLAG )
         { REAL emdls = *(REAL*)get_extra(q_info->id,mi->elmodulus);
           val *= emdls;
           for ( i = 0 ; i < q_info->vcount ; i++ )
               for ( j = 0 ; j < SDIM ; j++ )
                    q_info->grad[i][j] *= emdls;
         }
         mi->procvalue[me] += sign*val;
         mi->procabstotal[me] += fabs(val);
         if ( mi->flags & Q_COMPOUND )
         { if ( q_info->vcount > MAXCOORD+2 )
             kb_error(2181,
"Too many vertices in method for compound quantity, due to lazy programmer.\n",
RECOVERABLE);
           for ( i = 0 ; i < q_info->vcount ; i++ )
             for ( j = 0 ; j < SDIM ; j++ )
               mi->grad[i][j] = q_info->grad[i][j];
         }
         for ( m = 0 ; m < MMAXQUANTS ; m++ )
         { struct gen_quant *q;
           if ( mi->quants[m] < 0 )
              continue;
           q = GEN_QUANT(mi->quants[m]);
           if ( !(mi->flags & Q_COMPOUND) )
           for ( i = 0 ; i < q_info->vcount ; i++ )
           { REAL c;
             REAL wforce[MAXCOORD];  /* unwrapped forces */
             REAL *ff;
             v = q_info->v[i];
             if ( q_info->wraps[i] )
             {  (*sym_form_pullback)(q_info->x[i],wforce,q_info->grad[i],
                              q_info->wraps[i]);
                ff = wforce;
             }
             else ff = q_info->grad[i];
             
             c = sign*mi->modulus*q->modulus;
             if ( q->flags & Q_ENERGY & m_mode )
               m_add_grad(me,v,-1,ff,-c);
             else if ( q->flags & (Q_FIXED|Q_CONSERVED) & m_mode )
               m_add_grad(me,v,mi->quants[m],ff,c);
           }
        } // end for quants loop
     } // end if
   }
  }
 ) /* end of macro */

} /* m_calc_quant_grads */

/***********************************************************************
*
*  function: m_fix_grads()
*
*  purpose:  Processes add forces from other processes to own vertices.
*/
void m_fix_grads(void)
{ int me = GET_THREAD_ID;
  int pnum;
  int k;
  struct procforce *p;

  for ( pnum = 0 ; pnum < nprocs ; pnum++ )
  { for ( k = phead[me][pnum] ; k >= 0 ; k = p->next )
     { p = pbase[pnum] + k;
        m_apply_grad(p->v_id,p->qnum,p->f,1.0);
     }
  }
} // end m_fix_grads()
#endif

/***********************************************************************
*
*  function: calc_quant_grads()
*
*  purpose:  calculate gradients of quantities
*                Called by vol_project(), which does all other 
*                structure initializing and  messing around.
*                Also calculates quantity values themselves.
*
*/

void calc_quant_grads(
  int mode /* energy or constraint, or Q_COMPOUND for aiding hessian */
)
{ int i,k;
  struct element *e_ptr;
  struct gen_quant *q = NULL;
  volgrad *vgptr;  /* constraint gradients */
  int flag;  /* 0 if doing global quantities, 1 for local */
  vertex_id v;
  int type;  /* element type */
  struct method_instance  *mi;
  struct gen_quant_method *gm;
  int inum;
  struct qinfo *q_info = &(GET_THREAD_DATA->q_info);  /* data passing structure */
  int todo = 0; /* whether any to do */
  int global_needs;
#ifdef PROFILING_ENABLED
  __int64 grad_elapsed_time;
#endif

  PROF_START(calc_quant_grads);

  if ( q_info->grad == NULL )
    q_info_init(q_info,METHOD_GRADIENT);


  /* method initialization */
  pairs_start();
  comp_quant_stamp = 0;
  for ( type = 0 ; type < NUMELEMENTS ; type++ ) quant_flags[type] = 0;
  for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
  { int j;
    mi = METH_INSTANCE(k); /* since some init may have moved things */
    if ( mi->flags & Q_DELETED ) continue;
    mi->stamp = 0;  /* so only current methods used in eval_all() */
    gm = basic_gen_methods + mi->gen_method;
    mi->flags |= Q_DOTHIS;
    for ( j = 0 ; j < MMAXQUANTS ; j++ )
    { 
      if ( mi->quants[j] >= 0 ) 
        q = GEN_QUANT(mi->quants[j]); 
      else 
        q = NULL;
      if ( !q || (q->modulus==0.0) || !(q->flags & mode & ~Q_COMPOUND) ||
            (mi->modulus==0.0) )
        mi->flags &= ~Q_DOTHIS;
      else
      { mi->flags |= Q_DOTHIS;
        mi->newvalue = 0.0;
        mi->abstotal = 0.0;
        mi->timestamp = global_timestamp;
        quant_flags[basic_gen_methods[mi->gen_method].type] |= mode;
        method_init(gm,METHOD_GRADIENT,mi);
        todo = 1;
        break;
      }
    }
  }
  if ( !todo ) 
  { PROF_FINISH(calc_quant_grads);
    return;
  }
  
  if ( compound_quant_list_head >= 0 )
  { if ( !vgradbase ) vgrad_init();
    for (  k=LOW_INST ; k < meth_inst_count ; k++ )
    { mi = METH_INSTANCE(k);
      if ( mi->flags & Q_COMPOUND )
      { mi->grad = dmatrix(0,MAXVCOUNT,0,SDIM);
      }
    }
  }

  for ( type = VERTEX ; type <= BODY ; type++ )
  if ( quant_flags[type] & mode )
  { int meth_offset = get_meth_offset(type); 
  
    global_needs = global_meth_needs(type);
    
#if defined(SHARED_MEMORY)
    if ((compound_quant_list_head == -1) && ((nprocs > 1) || threadflag) ) 
    { 
      if ( el_list_timestamp[VERTEX] < top_timestamp )
         make_el_list(VERTEX);  /* need for force */
      if ( el_list_timestamp[type] < top_timestamp )
         make_el_list(type);
      for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
      { mi = METH_INSTANCE(k); 
        if ( mi->flags & Q_DELETED ) continue;
        if ( mi->flags & Q_DOTHIS )
          for ( i = 0 ; i < nprocs ; i++ )
          {  mi->procvalue[i] = 0.0;
             mi->procabstotal[i] = 0.0;
          }
      }
      for ( i = 0 ; i < nprocs ; i++ ) proc_total_area[i] = 0.0;
      for ( i = 0 ; i < nprocs ; i++ )
      { int j;
         ptop[i] = 0 ;
         if ( pbase[i] == NULL )
         { pmax[i] = 1000;
           pbase[i] = (struct procforce *)mycalloc(pmax[i],
              sizeof(struct procforce));
         }
         for ( j = 0 ; j < nprocs ; j++ ) phead[i][j] = -1;
      }
#ifdef SGI_MULTI
      if ( mpflag == M_INACTIVE ) m_rele_procs();  /* resume parked procs */
      mpflag = M_ACTIVE;
      m_fork(m_calc_quant_grads,type,mode);
      m_fork(m_fix_grads,0,0);
      m_park_procs();
      mpflag = M_INACTIVE; 
#endif
#ifdef THREADS
      m_type = type;
      m_mode = mode;
      thread_launch(TH_MULTI_QUANT_GRADS,type);
      thread_launch(TH_FIX_GRADS,0);
#endif

      /* sum separate process values */
      for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
      { mi = METH_INSTANCE(k); 
        if ( mi->flags & Q_DELETED ) continue;
        if ( mi->flags & Q_DOTHIS )
          for ( i = 0 ; i < nprocs ; i++ )
          { mi->newvalue += mi->procvalue[i];
            mi->abstotal += mi->procabstotal[i];
          }
      }
      for ( i = 0 ; i < nprocs ; i++ )
         binary_tree_add(web.total_area_addends,proc_total_area[i]);
    }
    else
#endif
    /* Don't put anything here; non-shared falls through!! */
    
    FOR_ALL_ELEMENTS(type,q_info->id)
    { int j;
      int setup_flag = 0;
      int needs;

      e_ptr = elptr(q_info->id);
      /* get setup flags */
      needs = global_needs;
      for ( k = 0 ; k < e_ptr->method_count ; k++ )
      { int mm;
        mm = ((int*)((char*)e_ptr+meth_offset))[k];
        mi = METH_INSTANCE(abs(mm));
        if ( (mi->flags & Q_DOTHIS) && (mi->type == type) )
          needs |= basic_gen_methods[mi->gen_method].flags;
      }
      inum = global_meth_inst_count[type];
      ++comp_quant_stamp;
      for ( flag = 0 ; flag < 2 ; flag++,inum = e_ptr->method_count,k=0 )
      { for ( k = 0 ; k < inum ; k++ )
        { int mm;
          int sign = 1;
          if ( flag ) 
          { mm = ((int*)((char*)e_ptr+meth_offset))[k];
            q_info->method = abs(mm);
            if ( mm < 0 ) sign = -1;
          }
          else  q_info->method = global_meth_inst[type][k];
          mi = METH_INSTANCE(q_info->method);
 
          if ( (mi->flags & Q_DOTHIS) && (mi->type == type) )
          { REAL c = 0;  /* net coefficient */
            REAL value;
            gm = basic_gen_methods + mi->gen_method;
            PROF_START(element_setup);
            if ( !setup_flag ) 
            { (*q_setup[type])(NULL,q_info,needs); setup_flag = 1; }
            PROF_FINISH(element_setup);
            mi = METH_INSTANCE(q_info->method);
            METHOD_PROFILING_START(mi,grad);
            for ( i = 0 ; i < q_info->vcount ; i++ ) /* methods don't know */
              for ( j = 0 ; j < SDIM ; j++ )          /* how many */
                  q_info->grad[i][j] = 0.0;
            value = (*gm->gradient)(q_info);
            if ( mi->flags & ELEMENT_MODULUS_FLAG )
            { REAL emdls = *(REAL*)get_extra(q_info->id,mi->elmodulus);
              value *= emdls;
              for ( i = 0 ; i < q_info->vcount ; i++ )
                for ( j = 0 ; j < SDIM ; j++ )
                  q_info->grad[i][j] *= emdls;
            }
            mi->newvalue += sign*value;
            mi->abstotal += fabs(value);
            if ( mi->flags & Q_COMPOUND ) 
            {
              for ( i = 0 ; i < q_info->vcount ; i++ )
              { for ( j = 0 ; j < SDIM ; j++ )
                  mi->grad[i][j] = sign*mi->modulus*q_info->grad[i][j];
              }
              mi->stamp = comp_quant_stamp;
            }


            for ( i = 0 ; i < q_info->vcount ; i++ )
            { 
              REAL wforce[MAXCOORD];  /* unwrapped forces */
              REAL *ff;
              v = q_info->v[i];
              if ( q_info->wraps[i] )
              { (*sym_form_pullback)(q_info->x[i],wforce,q_info->grad[i],
                                 q_info->wraps[i]);
                ff = wforce;
              }
              else ff = q_info->grad[i];
              for ( j = 0 ; j < MMAXQUANTS ; j++ )
              { if ( mi->quants[j] < 0 )
                  continue;
                q = GEN_QUANT(mi->quants[j]);
                if ( !(mi->flags & Q_COMPOUND) )
                { c = sign*mi->modulus*q->modulus;
                  if ( q->flags & Q_ENERGY & mode )
                  { REAL *f = get_force(v);
                    vector_add_smul(f,ff, -c, SDIM);
                  }
                  else if ( q->flags & (Q_FIXED|Q_CONSERVED) & mode )
                  { vgptr = get_bv_new_vgrad(q->fixnum,v);
                    vgptr->bb_id = q->b_id;
                    vgptr->qnum = mi->quants[j];
                    vector_add_smul(vgptr->grad,ff, c, SDIM);
                  }
                } 
              }
              if ( mode && (mi->flags & Q_COMPOUND) )
              { 
                  vgptr = get_bv_new_vgrad(mi->self_id,v);
                  vgptr->bb_id = mi->self_id;
                  vgptr->qnum = mi->self_id;
                  vector_add_smul(vgptr->grad,ff, sign*mi->modulus, SDIM);                 
              }
            }
            METHOD_PROFILING_END(mi,grad);
          }
        }
      }  /* end calculation of all method instances */

      /* check out compound quantities */
      for ( k = compound_quant_list_head ; k >= 0 ; k = q->next_compound )
      { q = GEN_QUANT(k);
        if ( (q->flags & mode) && (q->flags & Q_COMPOUND) ) 
        { for ( i = 0 ; i < q_info->vcount ; i++ )
          { REAL dummy,partials[MAXCOORD];
            comp_quant_vertex = i; /* so eval_all knows */ 
            eval_all(&q->expr,NULL,SDIM,&dummy,partials,NULLID);
            v = q_info->v[i];
            if ( q->flags & Q_ENERGY )
            { REAL *f = get_force(v);
              vector_add_smul(f,partials, -q->modulus, SDIM);
            }
            else 
            { 
              vgptr = get_bv_new_vgrad(q->fixnum,v);
              vgptr->bb_id = q->b_id;
              vgptr->qnum = k;
              vector_add_smul(vgptr->grad,partials, q->modulus, SDIM);
            }
          }
        }
      }
    }
  }

  for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
  { mi = METH_INSTANCE(k);
    if ( mi->flags & Q_DELETED ) continue;
    if ( mi->flags & Q_DOTHIS )
    {  mi->value = mi->modulus*mi->newvalue;
       mi->abstotal *= fabs(mi->modulus);
    }
  }

  /* combine methods to quantities */
  for ( k = 0 ; k < gen_quant_count ; k++ )
  { q = GEN_QUANT(k);
    if ( q->flags & Q_DELETED ) continue;
    if ( q->flags & mode ) 
    { q->value = q->volconst;
      q->abstotal = 0.0;
      q->timestamp = global_timestamp;
    }
  }
  for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
  { int j;
    mi = METH_INSTANCE(k);
    if ( mi->flags & Q_DELETED ) continue;
    
    for ( j = 0 ; j < MMAXQUANTS ; j++ )
    { if ( mi->quants[j] < 0 )
         continue;
      q = GEN_QUANT(mi->quants[j]);
      if ( q->flags & mode ) 
      { q->value += q->modulus*mi->value;
        q->abstotal += fabs(q->modulus)*mi->abstotal;
      }
    }
  }

  for ( k = 0 ; k < gen_quant_count ; k++ )
  { q = GEN_QUANT(k);
    if ( q->flags & Q_DELETED ) continue;
    if ( q->flags & mode ) 
      if ( (q->flags & Q_COMPOUND) && (q->modulus != 0.0) )
      {  q->value = q->modulus*eval(&q->expr,NULL,NULLID,NULL);
         q->abstotal = 1.0;
      }
  }

  if ( (mode & Q_FIXED) && web.torus_flag )
  { /* munge fixed volumes modulo torus volume */
    for (  k = 0 ; k < gen_quant_count ; k++ )
    { q = GEN_QUANT(k);
      if ( q->flags & Q_DELETED ) continue;
      if ( (q->flags & Q_FIXED) && (q->flags & TORUS_MODULO_MUNGE) ) 
          q->value -= q->modulus*web.torusv*
                  (int)(0.5+(q->value - q->target)/(q->modulus*web.torusv));
    }
  }

  /* take care of any cleanup */
  for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
  { mi = METH_INSTANCE(k); /* since some init may move things */
    if ( mi->flags & Q_DELETED ) continue;
    gm = basic_gen_methods + mi->gen_method;
    if ( gm->cleanup && mi->flags & Q_DOTHIS ) gm->cleanup();
  }

  if ( compound_quant_list_head >= 0 )
    for ( k = LOW_INST ; k < meth_inst_count ; k++ )
    { mi = METH_INSTANCE(k);
      if ( mi->flags & Q_DELETED ) continue;
      if ( mi->flags & Q_COMPOUND )
      { free_matrix(mi->grad); mi->grad = NULL;
      }
    }
    
  PROF_FINISH(calc_quant_grads);
} /* end calc_quant_grads() */


#if defined(SHARED_MEMORY)
static void m_hess_start(struct linsys *,REAL *);
static void m_hess_finish(struct linsys *,REAL *);
#endif

/***********************************************************************
*
*  function: calc_quant_hess()
*
*  purpose:  calculate hessians of quantities
*
*/

void calc_quant_hess(
  struct linsys *S, /* to gather hessian */
  int rhs_mode,     /* whether to do rhs */
  int hess_mode,    /* 1 for full hessian */
  REAL *rhs
)
{ int i,ii,k,j,jj,m,n;
  struct element *e_ptr;
  struct gen_quant *q = NULL;
  int flag;  /* 0 if doing global quantities, 1 for local */
  int type;  /* element type */
  struct method_instance  *mi;
  struct gen_quant_method *gm;
  int inum; 
  REAL g[MAXCOORD],*ggg;
  REAL **p1,**p2;
  struct hess_verlist *va,*vb;
  int mode = Q_ENERGY|Q_FIXED|Q_CONSERVED;
  REAL coeff; /* net modulus, including pressure if fixed quant */
  REAL ccoeff=0.0; /* net modulus */
  struct qinfo *q_info = &(GET_THREAD_DATA->q_info);  /* data passing structure */
  int todo = 0;
  MAT2D(seconds,2*MAXCOORD,2*MAXCOORD);
  int global_needs;
#ifdef PROFILING_ENABLED
  __int32 hess_elapsed_time[2];
#endif

  PROF_START(calc_quant_hess);

  if ( q_info->hess == NULL )
    q_info_init(q_info,METHOD_HESSIAN);

  if ( compound_quant_list_head >= 0 )
  {
    /* get total gradients for compound quantities */
    vgrad_init();
    calc_quant_grads(Q_COMPOUND|Q_FIXED|Q_ENERGY|Q_CONSERVED);
	if ( quantity_function_sparse_flag )
		add_vgrads_to_update(S);
    compound_hess_flag = CH_GRADS;
    for ( k = 0 ; k < gen_quant_count ; k++ )
    { q = GEN_QUANT(k);
      if ( q->flags & Q_DELETED ) continue;
      if ( !(q->flags & Q_COMPOUND ) ) continue;
      if ( q->flags & (Q_ENERGY|Q_FIXED|Q_CONSERVED) )
      { REAL coeff = q->modulus;
        if ( q->flags & (Q_FIXED|Q_CONSERVED) ) coeff *= -q->pressure; 

        if ( quantity_function_sparse_flag )
        { /* second partials of quantity wrt methods */
          REAL dummy,partials[2*MAXCOORD];
		  eval_second(&q->expr,NULL,q->method_count,&dummy,partials,seconds,NULLID);
          for ( i = 0 ; i < q->method_count ; i++ )
          { int ii = METH_INSTANCE(q->meth_inst[i])->global_low_rank;
            for ( j = 0 ; j < q->method_count ; j++ )   
            { int jj = METH_INSTANCE(q->meth_inst[j])->global_low_rank;
              S->low_rank_form[ii][jj] += coeff*seconds[i][j];
            }
          }
        }
        else /* old dense way */
        FOR_ALL_VERTICES(comp_quant_vi)
        { REAL dummy,partials[2*MAXCOORD];
          if ( get_vattr(comp_quant_vi) & FIXED ) continue;
          FOR_ALL_VERTICES(comp_quant_vj)
          { 
            if ( comp_quant_vi > comp_quant_vj ) continue;
            if ( get_vattr(comp_quant_vj) & FIXED ) continue;
            eval_second(&q->expr,NULL,2*SDIM,&dummy,partials,seconds,NULLID);
            for ( m = 0 ; m < SDIM ; m++ )
             for ( n = 0 ; n < SDIM ; n++ )
              seconds[m+SDIM][n] *= coeff;
            fill_mixed_entry(S,comp_quant_vj,comp_quant_vi,seconds+SDIM);
          }
        }

      }
    }
  }
  compound_hess_flag = 0;
  comp_quant_stamp = 0;

  /* method initialization */
  pairs_start();
  for ( type = 0 ; type < NUMELEMENTS ; type++ ) quant_flags[type] = 0;
  for ( k = LOW_INST  ; k < meth_inst_count  ;k++ )
    { mi = METH_INSTANCE(k);
      if ( mi->flags & Q_DELETED ) continue;
      mi->stamp = 0;  /* so only current methods used in eval_all() */
      gm = basic_gen_methods + mi->gen_method;
      mi->flags |= Q_DOTHIS;
      for ( j = 0 ; j < MMAXQUANTS ; j++ )
      { if ( mi->quants[j] < 0 )
           continue;
        q = GEN_QUANT(mi->quants[j]);
        if ( (!(mi->flags&Q_COMPOUND)  &&  
                        ((q->modulus == 0.0) || !(q->flags & mode)))
                  || (mi->modulus == 0.0) || 
             ( q->flags & Q_REDUNDANT ) )
          mi->flags &= ~Q_DOTHIS;
        else
        { mi->flags |= Q_DOTHIS;
          if ( (gm->hessian == NULL) || (gm->hessian == null_q_hess) )
          { sprintf(errmsg,"Method %s has no Hessian available.\n",gm->name);
            kb_error(1571,errmsg,RECOVERABLE);
          }
          mi->newvalue = 0.0;
          mi->abstotal = 0.0;
          mi->timestamp = global_timestamp;
          quant_flags[basic_gen_methods[mi->gen_method].type] |= mode;
          method_init(gm,METHOD_HESSIAN,mi);
          todo = 1;
          break;
        }
      }
    }
  if ( !todo )
  { PROF_FINISH(calc_quant_hess);
    return;
  }

  /* set up matrices in qinfo with lots of room */
  q_info->hess = dmatrix4(MAXVCOUNT,MAXVCOUNT,SDIM,SDIM);
  p1 = dmatrix(0,MAXCOORD-1,0,MAXCOORD-1);
  p2 = dmatrix(0,MAXCOORD-1,0,MAXCOORD-1);

  if ( compound_quant_list_head >= 0 )
    {  
      for (  k=LOW_INST ; k < meth_inst_count ; k++ )
      { mi = METH_INSTANCE(k);
        if ( mi->flags & Q_COMPOUND )
        { mi->grad = dmatrix(0,MAXVCOUNT,0,SDIM);
          mi->hess = dmatrix4(MAXVCOUNT,MAXVCOUNT,SDIM,SDIM);
        }
      }
    }

  for ( type = VERTEX ; type <= BODY ; type++ )
  if ( quant_flags[type] & mode )
  { int meth_offset = get_meth_offset(type); 
#if defined(SHARED_MEMORY)
    if ( (compound_quant_list_head == -1) && ((nprocs > 1) || threadflag) ) 
    { 
      if ( el_list_timestamp[VERTEX] < top_timestamp )
         make_el_list(VERTEX);  /* need for force */
      if ( el_list_timestamp[type] < top_timestamp )
         make_el_list(type);
      for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
      { mi = METH_INSTANCE(k); 
        if ( mi->flags & Q_DELETED ) continue;
        if ( mi->flags & Q_DOTHIS )
          for ( i = 0 ; i < nprocs ; i++ )
          {  mi->procvalue[i] = 0.0;
             mi->procabstotal[i] = 0.0;
          }
      }
      m_hess_mode = hess_mode;
      m_rhs_mode  = rhs_mode;
      m_hess_start(S,rhs);
#ifdef SGI_MULTI
      if ( mpflag == M_INACTIVE ) m_rele_procs();  /* resume parked procs */
      mpflag = M_ACTIVE;
      m_fork(m_calc_quant_hess,type,mode,rhs);
      m_park_procs();
      mpflag = M_INACTIVE; 
#endif
#ifdef THREADS
      m_type = type;
      m_mode = mode;
      thread_launch(TH_MULTI_QUANT_HESS,type);
#endif
      m_hess_finish(S,rhs);
      /* sum separate process values */
      for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
      { mi = METH_INSTANCE(k); 
        if ( mi->flags & Q_DELETED ) continue;
        if ( mi->flags & Q_DOTHIS )
          for ( i = 0 ; i < nprocs ; i++ )
          { mi->newvalue += mi->procvalue[i];
            mi->abstotal += mi->procabstotal[i];
          }
      }
    }
    else
#endif
   {
   
    global_needs = global_meth_needs(type);
    FOR_ALL_ELEMENTS(type,q_info->id)
    { int setup_flag = 0;
      int needs;
      ++comp_quant_stamp;
      e_ptr = elptr(q_info->id);
      /* get setup flags */
      needs = global_needs;
      for ( k = 0 ; k < e_ptr->method_count ; k++ )
      { int mm;
        mm = ((int*)((char*)e_ptr+meth_offset))[k];
        mi = METH_INSTANCE(abs(mm));
        if ( (mi->flags & Q_DOTHIS) && (mi->type == type) )
        needs |= basic_gen_methods[mi->gen_method].flags;
      }
      inum = global_meth_inst_count[type];
      for ( flag = 0 ; flag < 2 ; flag++,inum = e_ptr->method_count,k=0 )
        for ( k = 0 ; k < inum ; k++ )
        { int mm;
          int sign = 1;
          if ( flag ) 
          { mm = ((int*)((char*)e_ptr+meth_offset))[k];
            q_info->method = abs(mm);
            if ( mm < 0 ) sign = -1;
          }
          else  q_info->method = global_meth_inst[type][k];
          mi = METH_INSTANCE(q_info->method);
          if ( (mi->flags & Q_DOTHIS) && (mi->type == type) )
          { REAL value;

            PROF_START(element_setup);
            if ( !setup_flag ) 
            { (*q_setup[type])(S,q_info,needs); setup_flag = 1; }
            PROF_FINISH(element_setup);
            
            coeff = ccoeff = 0.0;
            for ( j = 0 ; j < MMAXQUANTS ; j++ )
            { 
              if ( mi->quants[j] < 0 ) 
                continue;
              q = GEN_QUANT(mi->quants[j]);
              if ( q->flags & (Q_FIXED|Q_CONSERVED) )
              { ccoeff += sign*q->modulus*mi->modulus; 
                coeff += -q->pressure*sign*q->modulus*mi->modulus; 
              }
              else 
                coeff += sign*q->modulus*mi->modulus;      
            }
             
            METHOD_PROFILING_START(mi,hess);
            gm = basic_gen_methods + mi->gen_method;
            zerohess(q_info);
            if ( hess_mode ) value = (*gm->hessian)(q_info);
            else value = (*gm->gradient)(q_info);
            if ( mi->flags & ELEMENT_MODULUS_FLAG )
            { REAL emdls = *(REAL*)get_extra(q_info->id,mi->elmodulus);
              value *= emdls;
              for ( i = 0 ; i < q_info->vcount ; i++ )
                for ( j = 0 ; j < SDIM ; j++ )
                  q_info->grad[i][j] *= emdls;
              for ( i = 0 ; i < q_info->vcount ; i++ )
               for ( ii = 0 ; ii < q_info->vcount ; ii++ )
                for ( j = 0 ; j < SDIM ; j++ )
                 for ( jj = 0 ; jj < SDIM ; jj++ )
                   q_info->hess[i][ii][j][jj] *= emdls;
            }
            mi->newvalue += sign*value;
            mi->abstotal += fabs(value);

            /* unwrap */
            if ( sym_flags & NEED_FORM_UNWRAPPING )
            { /* gradient */
              REAL grad[MAXCOORD];
              for ( i = 0 ; i < q_info->vcount ; i++ )
              { if ( q_info->wraps[i] )
                { (*sym_form_pullback)(q_info->x[i],grad,q_info->grad[i],
                                  q_info->wraps[i]);
                  for ( j = 0 ; j < SDIM ; j++ ) q_info->grad[i][j] = grad[j];
                }
              }
              if ( hess_mode )
              { for ( i = 0 ; i < q_info->vcount ; i++ )
                for ( ii = 0 ; ii < q_info->vcount ; ii++ )
                { if ( q_info->wraps[i] )
                    for ( jj = 0 ; jj < SDIM ; jj++ )
                    { REAL tmp[MAXCOORD];
                      for ( j = 0 ; j < SDIM ; j++ ) 
                            tmp[j]=q_info->hess[i][ii][j][jj];
                      (*sym_form_pullback)(q_info->x[i],grad,tmp,q_info->wraps[i]);
                      for ( j = 0 ; j < SDIM ; j++ )
                        q_info->hess[i][ii][j][jj] = grad[j];
                    }
                  if ( q_info->wraps[ii] )
                    for ( j = 0 ; j < SDIM ; j++ )
                    { (*sym_form_pullback)(q_info->x[ii],grad,
                           q_info->hess[i][ii][j],q_info->wraps[ii]);
                      for ( jj = 0 ; jj < SDIM ; jj++ )
                         q_info->hess[i][ii][j][jj] = grad[jj];
                    }
                 }
               }
             }

                
            if ( mi->flags & Q_COMPOUND ) 
            { mi->vlist = q_info->v; /* for eval_sec */
              for ( i = 0 ; i < q_info->vcount ; i++ )
                 for ( m = 0 ; m < SDIM ; m++ )
                    mi->grad[i][m] = sign*mi->modulus*q_info->grad[i][m];
              for ( i = 0 ; i < q_info->vcount ; i++ )
                for ( j = 0 ; j < q_info->vcount ; j++ )
                 for ( m = 0 ; m < SDIM ; m++ )
                  for ( n = 0 ; n < SDIM ; n++ )
                    mi->hess[i][j][m][n] = sign*mi->modulus*q_info->hess[i][j][m][n];
              mi->stamp = comp_quant_stamp;
            }
           else
           {
             for ( i = 0 ; i < q_info->vcount ; i++ )
             { REAL grad[MAXCOORD];
               va = get_vertex_vhead(q_info->v[i]);
               for ( j = 0 ; j < SDIM ; j++ )
                    grad[j] = coeff*q_info->grad[i][j];
               fill_grad(S,va,grad,rhs);
             }

             /* second derivatives */
             if ( hess_mode && (mode & (Q_FIXED|Q_ENERGY|Q_CONSERVED))  )
               for ( i = 0 ; i < q_info->vcount ; i++ )
                 { va = get_vertex_vhead(q_info->v[i]);
                   if ( va->freedom == 0 ) continue;

                   for ( j = i ; j < q_info->vcount ; j++ )
                   { vb = get_vertex_vhead(q_info->v[j]);
                     if ( vb->freedom == 0 ) continue;
                     for ( n = 0 ; n < SDIM ; n++ )
                       for ( m = 0 ; m < SDIM ; m++ )
                         q_info->hess[i][j][m][n] *= coeff;
                     fill_mixed_entry(S,q_info->v[i],q_info->v[j],q_info->hess[i][j]);

                     if ( (i != j) && (q_info->v[i] == q_info->v[j]) ) /* also transpose */
                     { MAT2D(transpose,MAXCOORD,MAXCOORD);
                       for ( n = 0 ; n < SDIM ; n++ )
                         for ( m = 0 ; m < SDIM ; m++ )
                           transpose[m][n] = q_info->hess[i][j][n][m];
                       fill_mixed_entry(S,q_info->v[i],q_info->v[j],transpose);
                     }
                   } /* end inner vertex loop */

                   /* fixed quantity gradients for left side */
                   for ( j = 0 ; j < MMAXQUANTS ; j++ )
                   { if ( mi->quants[j] < 0 )
                       continue;
                     q = GEN_QUANT(mi->quants[j]);
                     if ( q->flags & (Q_FIXED|Q_CONSERVED) )
                     { /* find entry */
                       int currentrow;
                       if ( va->proj )
                       { vec_mat_mul(q_info->grad[i],va->proj,g,SDIM,
                                    va->freedom);
                         ggg = g;
                       }
                       else ggg = q_info->grad[i];
                       currentrow = S->quanrowstart + mi->quants[j];
                       ccoeff = sign*q->modulus*mi->modulus;
                       for ( m = 0 ; m < va->freedom ; m++ )
                         sp_hash_search(S,va->rownum+m,currentrow,ccoeff*ggg[m]);
                     }
                   }
                 } /* end second derivatives */
               } /* end non-compound */
               METHOD_PROFILING_END(mi,hess);
            } /* end if */ 
        } /* end method instance loop */

        /* Here we take care of compound quantities */
      for ( k = compound_quant_list_head ; k >= 0 ; k = q->next_compound )
      { q = GEN_QUANT(k);
        if ( (q->flags & mode) && (q->flags & Q_COMPOUND) && (q->modulus != 0.0) ) 
        {
          for ( i = 0 ; i < q_info->vcount ; i++ )
          { REAL dummy,partials[MAXCOORD];
            REAL grad[MAXCOORD];
            comp_quant_vertex = i; /* so eval_all knows */ 
            comp_quant_type = type;
            eval_all(&q->expr,NULL,SDIM,&dummy,partials,NULLID);
            va = get_vertex_vhead(q_info->v[i]);
            for ( j = 0 ; j < SDIM ; j++ )
                 grad[j] = q->modulus*partials[j];
            fill_grad(S,va,grad,rhs);

            /* fixed quantity gradients for left side */
            if ( (q->flags & (Q_FIXED|Q_CONSERVED)) && hess_mode )
            { /* find entry */
              int currentrow;
              if ( va->proj )
              { vec_mat_mul(grad,va->proj,g,SDIM, va->freedom);
                ggg = g;
              }
              else ggg = grad;
              currentrow = S->quanrowstart + k;
              for ( m = 0 ; m < va->freedom ; m++ )
              { sp_hash_search(S,va->rownum+m,currentrow,q->modulus*ggg[m]);
              }
            }
          }

          /* second derivatives */
          compound_hess_flag = CH_HESS;
          if ( hess_mode )
            for ( i = 0 ; i < q_info->vcount ; i++ )
            { REAL dummy[MAXCOORD];
              REAL partials[MAXCOORD];
              va = get_vertex_vhead(q_info->v[i]);
              if ( va->freedom == 0 ) continue;

              for ( j = i ; j < q_info->vcount ; j++ )
              { vb = get_vertex_vhead(q_info->v[j]);
                if ( vb->freedom == 0 ) continue;
                comp_quant_vertexi = i; /* so eval_all knows */ 
                comp_quant_vertexj = j; /* so eval_all knows */ 
                eval_second(&q->expr,NULL,SDIM,dummy,partials,seconds,NULLID);
                for ( n = 0 ; n < SDIM ; n++ )
                  for ( m = 0 ; m < SDIM ; m++ )
                    q_info->hess[i][j][m][n] = q->modulus*seconds[m][n];
                fill_mixed_entry(S,q_info->v[i],q_info->v[j],q_info->hess[i][j]);

                if ( (i != j) && (q_info->v[i] == q_info->v[j]) ) /* also transpose */
                { MAT2D(transpose,MAXCOORD,MAXCOORD);
                  for ( n = 0 ; n < SDIM ; n++ )
                    for ( m = 0 ; m < SDIM ; m++ )
                      transpose[m][n] = q_info->hess[i][j][n][m];
                  fill_mixed_entry(S,q_info->v[i],q_info->v[j],transpose);
                }
              } /* end inner vertex loop */

            } /* end second derivatives */
          compound_hess_flag = 0;
         }
       } /* end compound quantities */
      } /* end all element loop */
   }
  }  /* end single thread */
  
  /* free stuff */
  free_matrix4(q_info->hess);
  free_matrix(p1);
  free_matrix(p2);

  if ( compound_quant_list_head >= 0 )
  for ( k = LOW_INST ; k < meth_inst_count ; k++ )
  { mi = METH_INSTANCE(k);
    if ( mi->flags & Q_COMPOUND )
    { free_matrix(mi->grad); mi->grad = NULL;
      free_matrix4(mi->hess); mi->hess = NULL;
    }
  }

  for ( k = LOW_INST ; k < meth_inst_count ; k++ )
  { mi = METH_INSTANCE(k);
    if ( mi->flags & Q_DELETED ) continue;
    if ( mi->flags & Q_DOTHIS )
    {  mi->value = mi->modulus*mi->newvalue;
       mi->abstotal *= fabs(mi->modulus);
    }
  }

  /* combine methods to quantities */
  for (  k = 0 ; k < gen_quant_count ; k++ )
  { q = GEN_QUANT(k);
    if ( q->flags & Q_DELETED ) continue;
    if ( q->flags & mode ) 
    { q->value = q->volconst;
      q->abstotal = 0.0;
      q->timestamp = global_timestamp;
    }
  }
  for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
    { mi = METH_INSTANCE(k);
      if ( mi->flags & Q_DELETED ) continue;
      if ( mi->flags & Q_COMPOUND ) continue;
      gm = basic_gen_methods + mi->gen_method;
      for ( j = 0 ; j < MMAXQUANTS ; j++ )
      { if ( mi->quants[j] < 0 ) 
          continue;
        q = GEN_QUANT(mi->quants[j]);
        if ( q->flags & mode ) 
        { q->value += q->modulus*mi->value;
          q->abstotal += fabs(q->modulus)*mi->abstotal;
        }
      }
    }
  for ( k = compound_quant_list_head ; k >= 0 ; k = q->next_compound )
  { q = GEN_QUANT(k);
    if ( (q->flags & mode) && ( q->flags & Q_COMPOUND ) && ( q->modulus != 0) )
    {  q->value = q->modulus*eval(&q->expr,NULL,NULLID,NULL);
       q->abstotal = 1.0;
    }
  }

  if ( (mode & Q_FIXED) && web.torus_flag )
  { /* munge fixed volumes modulo torus volume */
    for ( k = 0 ; k < gen_quant_count ; k++ )
    { q = GEN_QUANT(k);
      if ( q->flags & Q_DELETED ) continue;
      if ( (q->flags & Q_FIXED) 
             && (q->flags & TORUS_MODULO_MUNGE) ) 
          q->value -= q->modulus*web.torusv*
                    (int)(0.5+(q->value - q->target)/(q->modulus*web.torusv));
    }
  }

  /* take care of any cleanup */
  for ( k = LOW_INST  ; k < meth_inst_count  ; k++ )
  { mi = METH_INSTANCE(k); /* since some init may move things */
    if ( mi->flags & Q_DELETED ) continue;
    gm = basic_gen_methods + mi->gen_method;
    if ( gm->cleanup && mi->flags & Q_DOTHIS ) gm->cleanup();
  }

  vgrad_end();
 
  PROF_FINISH(calc_quant_hess);
} // end calc_quant_hess()

#if defined(SHARED_MEMORY)
/* SGI multiple processor stuff */

/**********************************************************************
    Each thread gathers its Hessian entries in a hash table of its own,
    in a copy of the linear system, and its part of the right side in
    a vector of its own, so methods and the fill functions work just 
    as they do with one thread. 
**********************************************************************/

/********************************************************************
* 
* function: m_hess_start()
*
* purpose: Set up linear system and right side for each thread.
*/
static void m_hess_start(struct linsys *S, REAL *rhs)
{ int p;
  int size = SDIM*(web.skel[VERTEX].max_ord+10)/nprocs + 100;

  m_linsys = (struct linsys *)temp_calloc(nprocs,sizeof(struct linsys));
  m_rhs = (REAL **)temp_calloc(nprocs,sizeof(REAL*));
  for ( p = 0 ; p < nprocs ; p++ )
  { m_linsys[p].A_rows = S->A_rows;
    m_linsys[p].optparamrowstart = S->optparamrowstart;
    m_linsys[p].bodyrowstart = S->bodyrowstart;
    m_linsys[p].quanrowstart = S->quanrowstart;
    m_linsys[p].total_rows = S->total_rows;
    sp_hash_init(m_linsys+p,size);
    if ( rhs )
      m_rhs[p] = (REAL *)temp_calloc(S->total_rows,sizeof(REAL));
  }
} // end m_hess_start()

/********************************************************************
* 
* function: m_hess_finish()
*
* purpose: Combine linear systems and right sides of all threads.
*/
static void m_hess_finish(struct linsys *S, REAL *rhs)
{ int p,i;

  for ( p = 0 ; p < nprocs ; p++ )
  { struct sp_entry *e = m_linsys[p].hashtable;
    for ( i = 0 ; i < m_linsys[p].table_size ; i++,e++ )
      if ( e->row != HASHEMPTY )
        sp_hash_search(S,e->row,e->col,e->value);
    temp_free((char*)m_linsys[p].hashtable);
    if ( rhs )
    { for ( i = 0 ; i < S->total_rows ; i++ )
        rhs[i] += m_rhs[p][i];
      temp_free((char*)m_rhs[p]);
    }
  }
  temp_free((char*)m_rhs); m_rhs = NULL;
  temp_free((char*)m_linsys); m_linsys = NULL;
} // end m_hess_finish()

/***********************************************************************
*
*  function: m_calc_quant_hess()
*
*  purpose:  calculate hessians of quantities
*                Called by calc_quant_hess() per processor
*
*/

void m_calc_quant_hess(
  int type,    /* element type */
  int mode,    /* ENERGY, FIXED, or INFO_ONLY */
  REAL *rhs,   /* right side, for this thread only */
  struct linsys *S  /* to gather hessian, for this thread only */
)
{ (void)mode;
  int i,n,j,m,nn;
  struct element *e_ptr;
  struct gen_quant *q;
  int flag;  /* 0 if doing global quantities, 1 for local */
  struct gen_quant_method *gm;
  struct method_instance  *mi;
  int inum;
  struct qinfo *q_info = &(GET_THREAD_DATA->q_info);  /* data passing structure */
  int meth_offset = get_meth_offset(type); 
  int me = GET_THREAD_ID;
  int start,end,bin;
  REAL coeff,ccoeff=0.0;
  struct hess_verlist *va,*vb;
  REAL g[MAXCOORD],*ggg;
  int global_needs;

  /* set up matrices in qinfo with lots of room */

  if ( q_info->grad == NULL )
    q_info_init(q_info,METHOD_HESSIAN);

  if ( q_info->hess ) /* left over from an error */
    free_matrix4(q_info->hess);
  q_info->hess = dmatrix4(MAXVCOUNT,MAXVCOUNT,SDIM,SDIM);

  global_needs = global_meth_needs(type);
  bin = (web.skel[type].count + nprocs - 1)/nprocs;
  start = me*bin;
  end = start + bin;
  if ( end > web.skel[type].count ) end = web.skel[type].count;
  for ( nn = start ; nn < end ; nn++ )
  { int k;
    int setup_flag = 0;
    int needs;

    q_info->id = el_list[type][nn]; 
    e_ptr = elptr(q_info->id);

    /* get setup flags */
    needs = global_needs;
    for ( k = 0 ; k < e_ptr->method_count ; k++ )
    { int mm;
      mm = ((int*)((char*)e_ptr+meth_offset))[k];
      mi = METH_INSTANCE(abs(mm));
      if ( (mi->flags & Q_DOTHIS) && (mi->type == type) )
        needs |= basic_gen_methods[mi->gen_method].flags;
    }

    inum = global_meth_inst_count[type];
    for ( flag = 0 ; flag < 2 ; flag++,inum = e_ptr->method_count,k=0 )
     for ( k = 0 ; k < inum ; k++ )
     { int mm,ii,jj;
       int sign = 1;
       REAL value;
       if ( flag ) 
       { mm = ((int*)((char*)e_ptr+meth_offset))[k];
         q_info->method = abs(mm);
         if ( mm < 0 ) sign = -1;
       }
       else  q_info->method = global_meth_inst[type][k];
       mi = METH_INSTANCE(q_info->method);
       if ( (mi->flags & Q_DOTHIS) && (mi->type == type) )
        { coeff = 0.0;
          for ( j = 0 ; j < MMAXQUANTS ; j++ )
          { if ( mi->quants[j] < 0 )
              continue;
            q = GEN_QUANT(mi->quants[j]);
            if ( q->flags & (Q_FIXED|Q_CONSERVED) )
              coeff += -q->pressure*sign*q->modulus*mi->modulus; 
            else
              coeff += sign*q->modulus*mi->modulus;
          }
           
          if ( !setup_flag ) 
          { (*q_setup[type])(S,q_info,needs); setup_flag = 1; }
          gm = basic_gen_methods + mi->gen_method;
          zerohess(q_info);

          if ( m_hess_mode ) value = (*gm->hessian)(q_info);
          else value = (*gm->gradient)(q_info); 
          if ( mi->flags & ELEMENT_MODULUS_FLAG )
          { REAL emdls = *(REAL*)get_extra(q_info->id,mi->elmodulus);
            value *= emdls;
            for ( i = 0 ; i < q_info->vcount ; i++ )
              for ( j = 0 ; j < SDIM ; j++ )
                q_info->grad[i][j] *= emdls;
            for ( i = 0 ; i < q_info->vcount ; i++ )
                 for ( ii = 0 ; ii < q_info->vcount ; ii++ )
              for ( j = 0 ; j < SDIM ; j++ )
               for ( jj = 0 ; jj < SDIM ; jj++ )
                 q_info->hess[i][ii][j][jj] *= emdls;
          }
          mi->procvalue[me] += sign*value;
          mi->procabstotal[me] += fabs(value);

          /* unwrap */
          if ( sym_flags & NEED_FORM_UNWRAPPING )
          { /* gradient */
            int ii,jj;
            REAL grad[MAXCOORD];
            for ( i = 0 ; i < q_info->vcount ; i++ )
            {
               if ( q_info->wraps[i] )
               { (*sym_form_pullback)(q_info->x[i],grad,q_info->grad[i],
                                q_info->wraps[i]);
                  for ( j = 0 ; j < SDIM ; j++ ) q_info->grad[i][j] = grad[j];
               }
            }
            if ( m_hess_mode )
              for ( i = 0 ; i < q_info->vcount ; i++ )
               for ( ii = 0 ; ii < q_info->vcount ; ii++ )
               { if ( q_info->wraps[i] )
                   for ( jj = 0 ; jj < SDIM ; jj++ )
                   { REAL tmp[MAXCOORD];
                      for ( j = 0 ; j < SDIM ; j++ ) 
                        tmp[j]=q_info->hess[i][ii][j][jj];
                      (*sym_form_pullback)(q_info->x[i],grad,tmp,q_info->wraps[i]);
                      for ( j = 0 ; j < SDIM ; j++ )
                        q_info->hess[i][ii][j][jj] = grad[j];
                    }
                  if ( q_info->wraps[ii] )
                   for ( j = 0 ; j < SDIM ; j++ )
                   { 
                      (*sym_form_pullback)(q_info->x[ii],grad,q_info->hess[i][ii][j],
                                                   q_info->wraps[ii]);
                       for ( jj = 0 ; jj < SDIM ; jj++ )
                           q_info->hess[i][ii][j][jj] = grad[jj];
                   }
               }
          }

          for ( i = 0 ; i < q_info->vcount ; i++ )
            { REAL grad[MAXCOORD];
               va = get_vertex_vhead(q_info->v[i]);
               for ( j = 0 ; j < SDIM ; j++ )
                  grad[j] = coeff*q_info->grad[i][j];
               fill_grad(S,va,grad,rhs);
            }
          /* second derivatives */
          if ( m_hess_mode )
           for ( i = 0 ; i < q_info->vcount ; i++ )
            { va = get_vertex_vhead(q_info->v[i]);
               if ( va->freedom == 0 ) continue;

               for ( j = i ; j < q_info->vcount ; j++ )
               { vb = get_vertex_vhead(q_info->v[j]);
                 if ( vb->freedom == 0 ) continue;
                 for ( n = 0 ; n < SDIM ; n++ )
                    for ( m = 0 ; m < SDIM ; m++ )
                       q_info->hess[i][j][m][n] *= coeff;
                 fill_mixed_entry(S,q_info->v[i],q_info->v[j],
                      q_info->hess[i][j]);
                 if ( (i != j) && (q_info->v[i] == q_info->v[j]) )
                 { /* also transpose */
                   MAT2D(transpose,MAXCOORD,MAXCOORD);
                   for ( n = 0 ; n < SDIM ; n++ )
                     for ( m = 0 ; m < SDIM ; m++ )
                       transpose[m][n] = q_info->hess[i][j][n][m];
                   fill_mixed_entry(S,q_info->v[i],q_info->v[j],transpose);
                 }

               } /* end inner vertex loop */

               /* fixed quantity gradients for left side */
               for ( j = 0 ; j < MMAXQUANTS ; j++ )
               { if ( mi->quants[j] < 0 ) 
                    continue;
                 q = GEN_QUANT(mi->quants[j]);
                 if ( q->flags & (Q_FIXED|Q_CONSERVED) )
                 { /* find entry */
                   int currentrow;
                   if ( va->proj )
                   { vec_mat_mul(q_info->grad[i],va->proj,g,SDIM,
                                va->freedom);
                     ggg = g;
                   }
                   else ggg = q_info->grad[i];
                   currentrow = S->quanrowstart + mi->quants[j];
                   ccoeff = sign*q->modulus*mi->modulus;
                   for ( m = 0 ; m < va->freedom ; m++ )
                     sp_hash_search(S,va->rownum+m,currentrow,ccoeff*ggg[m]);
                 }
               }
            } /* end second derivatives */
         } /* end if */ 
      } /* end method instance loop */
   } /* end all element loop */

  /* free stuff */
  free_matrix4(q_info->hess);
  q_info->hess = NULL;

} // end m_calc_quant_hess()
#endif

/*******************************************************************
*
*  function: q_vertex_setup()
* 
*  purpose:  calculate vertex attributes needed for quantities.
*/

void q_vertex_setup(
  struct linsys *S,
  struct qinfo *v_info,
  int needs  /* particular setup needs for current mode */
)
{ /* struct vertex *v_ptr = (struct vertex *)elptr(v_info->id); */
  int i,j;
  vertex_id q_id;

  /* W A R N I N G */
  /* Be sure to place all data consistently for all methods !!! */
  v_info->S = S;
  q_id = v_info->id;
  v_info->vcount = 1;
  v_info->v[0] = v_info->id;
  v_info->x[0] = get_coord(v_info->v[0]);
  if ( needs & NEED_WINGS ) /* pair of adjacent vertices */
  { facetedge_id right_fe;
    edge_id e_id[3];
    right_fe = get_vertex_fe(v_info->id);
    if ( !valid_id(right_fe) ) goto vset_exit;
    v_info->vcount++; 
    v_info->v[1] = get_fe_headv(right_fe);
    e_id[1] = get_fe_edge(right_fe);
    e_id[2] = get_next_tail_edge(e_id[1]);
    /* get incoming first, outgoing second, if possible */
    if ( positive_id(e_id[1]) && !positive_id(e_id[2]) )
    { edge_id etmp = e_id[1];
      e_id[1] = e_id[2];
      e_id[2] = etmp;
    }
    if ( !equal_id(e_id[1],e_id[2]) ) 
    { v_info->vcount++; 
      v_info->v[2] = get_edge_headv(e_id[2]);
    }

    for ( i = 1 ; i < v_info->vcount ; i++ )
    {
      v_info->x[i] = get_coord(v_info->v[i]);
      if ( web.symmetry_flag )
      { (*sym_wrap)(v_info->x[i],v_info->xx[i],get_edge_wrap(e_id[i]));
         v_info->x[i] = v_info->xx[i];
      }
      for ( j = 0 ; j < SDIM ; j++ )
         v_info->sides[0][i-1][j] = v_info->x[i][j] - v_info->x[0][j];
    }
  }

   if ( needs & NEED_MARKED_WINGS ) 
     { /* pair of marked edge vertices 
          for sqcurve_string_marked */
        edge_id thise,starte;
        edge_id e_id[MAXVCOUNT];
        memset(v_info->marked,0,sizeof(v_info->marked));
        starte = get_vertex_edge(v_info->id);
        i = 1;
        thise = starte;
        do
        {
          if ( !valid_id(thise) ) goto vset_exit;
          if ( (marked_edge_attr>0) && *EINT(thise,marked_edge_attr) )
          {
            e_id[i] = thise;
            v_info->vcount++; 
            v_info->v[i] = get_edge_headv(e_id[i]);
            v_info->marked[i-1] = *EINT(thise,marked_edge_attr);
            i++;
            if ( i >= MAXVCOUNT ) break;
          }
          thise = get_next_tail_edge(thise);
        } while ( !equal_id(thise,starte) );

        for ( i = 1 ; i < v_info->vcount ; i++ )
        {
          v_info->x[i] = get_coord(v_info->v[i]);
          if ( web.symmetry_flag )
          { (*sym_wrap)(v_info->x[i],v_info->xx[i],get_edge_wrap(e_id[i]));
             v_info->x[i] = v_info->xx[i];
          }
          for ( j = 0 ; j < SDIM ; j++ )
             v_info->sides[0][i-1][j] = v_info->x[i][j] - v_info->x[0][j];
        }
     }
  if ( needs & (NEED_FULL_STAR|NEED_PART_STAR) )  /* ring of facets */
  { facetedge_id fe,startfe,next_fe;
     edge_id e_id;
     int k=0;
     v_info->vcount = 1;
     if ( get_vattr(q_id) & BARE_NAKED ) goto nostar;
     fe = get_vertex_fe(q_id);
     if ( !valid_id(fe) ) goto nostar;
     if ( inverted(get_fe_facet(fe)) ) 
          fe = inverse_id(get_prev_edge(fe));
     startfe = fe;
     if ( get_vattr(q_id) & AXIAL_POINT )
     { /* want to walk around outside ring */
        facetedge_id fa,next_fe;
        WRAPTYPE wrap = get_fe_wrap(fe);
        WRAPTYPE wrap0 = wrap;
        REAL *y;
        v_info->axial_order = 0;
        next_fe = fa = get_next_edge(fe);
        do
        { v_info->v[k+1] = get_fe_tailv(next_fe);
          v_info->wraps[k+1] = wrap;
          y = get_coord(v_info->v[k+1]);
          (*sym_wrap)(y,v_info->sides[0][k],wrap);
          for ( j = 0 ; j < SDIM ; j++ )
              v_info->sides[0][k][j] -= v_info->x[0][j];
          v_info->vcount++;
          k++;
          if ( k >= MAXVCOUNT-1 )
          { sprintf(errmsg,
              "quantity_setup: More than %d vertices around vertex %s.\n",
                  MAXVCOUNT-1, ELNAME(v_info->id));
            kb_error(1337,errmsg,RECOVERABLE);
          }
          wrap = (*sym_compose)(wrap,get_fe_wrap(next_fe));
          next_fe = get_next_edge(next_fe);
          next_fe = inverse_id(get_next_facet(next_fe));
          next_fe = get_next_edge(next_fe);
          if ( next_fe == fa ) v_info->axial_order++;
        } while ( (next_fe != fa) || (*sym_compose)((*sym_inverse)(wrap),wrap0));
        v_info->flags &= ~INCOMPLETE_STAR;

     }
     else
     { /* normal vertex star */
       /* first, see if we have partial star, and if so, start at one end */
       fe = startfe;
       v_info->flags &= ~INCOMPLETE_STAR;
       do
       { next_fe = get_next_facet(fe);
         if ( equal_id(next_fe,fe) )
         { /* have end of star */
           startfe = fe;
           v_info->flags |= INCOMPLETE_STAR;
           if ( needs & NEED_FULL_STAR )
           { sprintf(errmsg,"Vertex %s does not have a complete star (as needed by some method instance).\n",ELNAME(v_info->id));
            kb_error(1573,errmsg,RECOVERABLE);
           }
           break;
         }
         fe = inverse_id(get_prev_edge(next_fe)); 
       } 
       while ( !equal_id(fe,startfe) );

       /* now do the actual work */
	   if ( needs & NEED_MARKED_WINGS )
		 memset(v_info->marked,0,sizeof(v_info->marked));
       do 
       { 
          e_id = get_fe_edge(fe);
          v_info->v[k+1] = get_edge_headv(e_id);
          if(web.symmetry_flag) v_info->wraps[k+1] = get_edge_wrap(e_id);
          get_edge_side(e_id,v_info->sides[0][k]);
		  if ( (marked_edge_attr>0) && *EINT(e_id,marked_edge_attr) )
	        v_info->marked[k] = 1;
 
          v_info->vcount++;
          k++;
          if ( k >= MAXVCOUNT-1 )
          { sprintf(errmsg,
              "quantity_setup: More than %d vertices around vertex %s.\n",
                 MAXVCOUNT-1, ELNAME(v_info->id));
               kb_error(1572,errmsg,RECOVERABLE);
          }
          if ( !equal_id(fe,startfe) && equal_id(fe,get_next_facet(fe)) )
            break; /* found end of partial star */
          fe = get_prev_edge(fe);
          next_fe = get_next_facet(fe);
          fe = inverse_id(next_fe);
       } while ( !equal_id(fe,startfe) );
     }
nostar: ;
  }
vset_exit: ; 
} // end q_vertex_setup()

/*******************************************************************
*
*  function: marked_run_end()
* 
*  purpose:  For sq_torsion. Follow marked edges from the head of an edge 
*            as long as they go straight on, to the first that bends away.
*            Puts head of that edge in vertex slot "bend" of e_info and 
*            the end of the straight stretch in slot "end".
*            e_info->marked[bend] is set to 0 if there is no bend, i.e.
*            if the curve ends, doubles back, or is straight all around.
*
*  return:   Number of further edges in line.
*/

static int marked_run_end(
  struct qinfo *e_info,
  edge_id e_id,    /* edge, oriented in the direction to go */
  int start,       /* e_info vertex index of head of e_id */
  int bend,        /* index to use for far end of bending edge */
  int end,         /* index to use for end of straight stretch */
  int errnum       /* for wrong number of marked edges at start */
)
{ edge_id ee_id,next_e = NULLID;
  vertex_id v_id = e_info->v[start];
  WRAPTYPE wrap = web.symmetry_flag ? e_info->wraps[start] : 0;
  REAL side[MAXCOORD],next_side[MAXCOORD],cr[MAXCOORD];
  REAL *x = e_info->x[start];
  REAL along;
  edge_id this_e = e_id;
  int count = 0;
  int found,j;

  for ( j = 0 ; j < SDIM ; j++ )
    side[j] = e_info->x[start][j] - e_info->x[1-start][j];
  e_info->marked[bend] = 0;
  for (;;)
  { /* end of stretch so far */
    e_info->v[end] = v_id;
    e_info->wraps[end] = wrap;
    if ( x != e_info->xx[end] )
      for ( j = 0 ; j < SDIM ; j++ ) e_info->xx[end][j] = x[j];
    e_info->x[end] = e_info->xx[end];

    /* the one other marked edge here */
    found = 0;
    for ( ee_id = get_next_tail_edge(inverse_id(this_e)) ; 
          !equal_id(ee_id,inverse_id(this_e)) ;
          ee_id = get_next_tail_edge(ee_id) )
      if ( (sqtor_marked_edge_attr>0) && *EINT(ee_id,sqtor_marked_edge_attr) )
      { next_e = ee_id; found++; }
    if ( found != 1 )
    { if ( count == 0 )
      { sprintf(errmsg,
          "sq_torsion method: Must be exactly two marked edges at vertex %s\n",
          ELNAME(v_id));
        kb_error(errnum,errmsg,RECOVERABLE);
      }
      /* give bend slot some valid vertex */
      e_info->v[bend] = v_id;
      e_info->wraps[bend] = wrap;
      e_info->x[bend] = e_info->xx[end];
      return count;
    }

    v_id = get_edge_headv(next_e);
    e_info->v[bend] = v_id;
    e_info->x[bend] = get_coord(v_id);
    if ( web.symmetry_flag )
    { wrap = (*sym_compose)(wrap,get_edge_wrap(next_e));
      (*sym_wrap)(e_info->x[bend],e_info->xx[bend],wrap);
      e_info->x[bend] = e_info->xx[bend];
    }
    e_info->wraps[bend] = wrap;
    for ( j = 0 ; j < SDIM ; j++ )
      next_side[j] = e_info->x[bend][j] - e_info->x[end][j];
    cross_prod(side,next_side,cr);
    along = SDIM_dot(side,next_side);
    if ( SDIM_dot(cr,cr) > STRAIGHT_SINE_SQ
                   *SDIM_dot(side,side)*SDIM_dot(next_side,next_side) )
    { e_info->marked[bend] = *EINT(next_e,sqtor_marked_edge_attr);
      return count;
    }
    if ( (along <= 0.0) || equal_element(next_e,e_id)
           || (count > web.skel[EDGE].count) )
      return count;

    /* straight on */
    x = e_info->x[bend];
    for ( j = 0 ; j < SDIM ; j++ ) side[j] = next_side[j];
    this_e = next_e;
    count++;
  }
} // end marked_run_end()

/*******************************************************************
*
*  function: q_edge_setup()
* 
*  purpose:  calculate edge attributes needed for quantities.
*/

void q_edge_setup(
  struct linsys *S,
  struct qinfo *e_info,
  int needs  /* particular setup needs for current mode */
)
{ int i,j;

  if ( web.modeltype == QUADRATIC ) 
  { q_edge_setup_q(e_info,needs); return; }
  if ( web.modeltype == LAGRANGE ) 
  { q_edge_setup_lagrange(e_info,needs); return; }


  /* W A R N I N G */
  /* Be sure to place all data consistently for all methods !!! */
  e_info->S = S;
  e_info->vcount = (web.representation == SIMPLEX) ? web.dimension : 2;
  e_info->v[0] = get_edge_tailv(e_info->id);
  e_info->v[1] = get_edge_headv(e_info->id);
  e_info->x[0] = get_coord(e_info->v[0]);
  e_info->x[1] = get_coord(e_info->v[1]);
  if ( web.symmetry_flag )
  { WRAPTYPE wrap = get_edge_wrap(e_info->id);
    (*sym_wrap)(e_info->x[1],e_info->xx[1],wrap);
    e_info->x[1] = e_info->xx[1];
    e_info->wraps[1] = wrap;
  }
  if ( web.representation == SIMPLEX )
  { vertex_id *v = get_edge_vertices(e_info->id);
    for ( i = 2 ; i < e_info->vcount ; i++ )
    { e_info->v[i] = v[i];
      e_info->x[i] = get_coord(v[i]);
    }
  }
  if ( needs & NEED_SIDE )
     for ( i = 0 ; i < SDIM ; i++ ) 
        e_info->sides[0][0][i] = e_info->x[1][i] - e_info->x[0][i];
  if ( needs & NEED_WINGS )
  { facetedge_id fe,left_fe,right_fe;
    e_info->vcount = 4; /* need wing vertices, also */
    fe = get_edge_fe(e_info->id);
    left_fe = inverse_id(get_prev_edge(fe));
    right_fe = inverse_id(get_prev_edge(get_next_facet(fe)));
    e_info->v[2] = get_fe_headv(left_fe);
    e_info->v[3] = get_fe_headv(right_fe);
    if ( web.symmetry_flag )
    { e_info->wraps[2] = get_edge_wrap(get_fe_edge(left_fe));
      e_info->wraps[3] = get_edge_wrap(get_fe_edge(right_fe));
    }
    for ( i = 2 ; i <= 3 ; i++ )
    {
      e_info->x[i] = get_coord(e_info->v[i]);
      if ( web.symmetry_flag )
      { (*sym_wrap)(e_info->x[i],e_info->xx[i],e_info->wraps[i]);
        e_info->x[i] = e_info->xx[i];
      }
      for ( j = 0 ; j < SDIM ; j++ )
         e_info->sides[0][i-1][j] = e_info->x[i][j] - e_info->x[0][j];
    }
  }
  if ( needs & NEED_MARKED_WINGS )
  { /* Vertices 2 and 3 are the far ends of the marked edges that come 
       before and after. Edges in line act as one long edge, whose ends
       are then added as vertices 4 and 5. */
    int count;

    e_info->vcount = 4;
    count = marked_run_end(e_info,inverse_id(e_info->id),0,2,4,6589);
    count += marked_run_end(e_info,e_info->id,1,3,5,6590);
    if ( count > 0 ) e_info->vcount = 6;
  } // end NEED_MARKED_WINGS

  if ( needs & NEED_STRING_STAR )
  { edge_id e_id1,e_id2 = e_info->id,e_id3;
     /* careful of weird packaging */
     e_info->vcount = 4;  /* need vertices of adjacent edges also */
     e_id1 = inverse_id(get_next_tail_edge(e_id2));
     e_id3 = inverse_id(get_next_head_edge(e_id2));
     /* have to leave first two vertices in place for other methods */
     e_info->v[2] = get_edge_tailv(e_id1);                                     
     e_info->v[3] = get_edge_headv(e_id3);
     for ( j = 2 ; j < 4  ; j++ ) e_info->x[j] = get_coord(e_info->v[j]);
     if ( web.symmetry_flag )
     { /* all relative to tail of this edge */
       e_info->wraps[2] = get_edge_wrap(inverse_id(e_id1));
       e_info->wraps[3] = (*sym_compose)(e_info->wraps[1],get_edge_wrap(e_id3));
       for ( j = 2 ; j < 4  ; j++ )
       { (*sym_wrap)(e_info->x[j],e_info->xx[j],e_info->wraps[j]);
         e_info->x[j] = e_info->xx[j];
       }
     }
     for ( j = 0 ; j < SDIM ; j++ ) 
     { 
        e_info->sides[0][0][j] = e_info->x[1][j] - e_info->x[0][j];
        e_info->sides[0][1][j] = e_info->x[0][j] - e_info->x[2][j];
        e_info->sides[0][2][j] = e_info->x[3][j] - e_info->x[1][j];
     }
  }
  if ( needs & NEED_GAUSS )
  { int m;
    for ( m = 0 ; m < gauss1D_num ; m++ )
      for ( i = 0 ; i < SDIM ; i++ )
         e_info->gauss_pt[m][i] = gauss1poly[0][m]*e_info->x[0][i]
                                + gauss1poly[1][m]*e_info->x[1][i];
  }
} // end q_edge_setup()

/*******************************************************************
*
*  function: q_edge_setup_q()
* 
*  purpose:  calculate edge attributes needed for quantities.
*                For quadratic model.
*/

void q_edge_setup_q(
  struct qinfo *e_info,
  int needs  /* particular setup needs for current mode */
)
{ int i,j;

  /* W A R N I N G */
  /* Be sure to place all data consistently for all methods !!! */

  e_info->vcount = (web.representation == SIMPLEX) ? web.dimension : 3;
  e_info->v[0] = get_edge_tailv(e_info->id);
  e_info->v[1] = get_edge_midv(e_info->id);
  e_info->v[2] = get_edge_headv(e_info->id);
  e_info->x[0] = get_coord(e_info->v[0]);
  e_info->x[1] = get_coord(e_info->v[1]);
  e_info->x[2] = get_coord(e_info->v[2]);
  if ( web.symmetry_flag )
  { WRAPTYPE wrap = get_edge_wrap(e_info->id);
    if ( inverted(e_info->id) )
    { wrap = (*sym_inverse)(wrap);
      (*sym_wrap)(e_info->x[0],e_info->xx[2],wrap);
      e_info->x[0] = e_info->xx[2];
      e_info->wraps[0] = wrap;
    }
    else 
    {
      (*sym_wrap)(e_info->x[2],e_info->xx[2],wrap);
      e_info->x[2] = e_info->xx[2];
      e_info->wraps[2] = wrap;
    } 
  }
  if ( needs & NEED_SIDE ) 
  { /* tangent vectors at gauss points */
    int m;
    REAL t; 
    for ( m = 0 ; m < gauss1D_num ; m++ )
      for ( i = 0 ; i < SDIM ; i++ )
      { for ( j = 0, t = 0.0 ; j < edge_ctrl ; j++ )
            t += gauss1polyd[j][m]*e_info->x[j][i];
         e_info->sides[m][0][i] = t;
      }
  }
  if ( needs & NEED_WINGS )
  { kb_error(1575,"Can't do quadratic model with edge WINGS (needed for some method instance).\n",RECOVERABLE);
  }

  if ( needs & NEED_GAUSS )
  { int m;
    REAL t; 
    for ( m = 0 ; m < gauss1D_num ; m++ )
      for ( i = 0 ; i < SDIM ; i++ )
      { for ( j = 0, t = 0.0 ; j < edge_ctrl ; j++ )
          t += gauss1poly[j][m]*e_info->x[j][i];
        e_info->gauss_pt[m][i] = t;
      }
  }
} // end q_edge_setup_q()


/*******************************************************************
*
*  function: q_edge_setup_lagrange()
* 
*  purpose:  calculate edge attributes needed for quantities.
*                For Lagrange model.
*/

void q_edge_setup_lagrange(
  struct qinfo *e_info,
  int needs  /* particular setup needs for current mode */
)
{ int i;
  int ctrl = web.skel[EDGE].ctrlpts;
  int dim = (web.representation==STRING) ? 1 : web.dimension - 1 ;
  struct gauss_lag *gl = &gauss_lagrange[dim][web.gauss1D_order];
  vertex_id *v;

  /* W A R N I N G */
  /* Be sure to place all data consistently for all methods !!! */

  e_info->vcount = ctrl;
  v = get_edge_vertices(e_info->id);
  if ( inverted(e_info->id) )
  for ( i = 0 ; i < ctrl ; i++ )
  { e_info->v[i] = v[ctrl-i-1];
    e_info->x[i] = get_coord(v[ctrl-i-1]);
  }
  else
  for ( i = 0 ; i < ctrl ; i++ )
  { e_info->v[i] = v[i];
    e_info->x[i] = get_coord(v[i]);
  }
  if ( web.symmetry_flag )
  { WRAPTYPE wrap = get_edge_wrap(e_info->id);
    (*sym_wrap)(e_info->x[ctrl-1],e_info->xx[ctrl-1],wrap);
    e_info->x[ctrl-1] = e_info->xx[ctrl-1];
    e_info->wraps[ctrl-1] = wrap;
  }
  if ( needs & NEED_SIDE ) 
  { /* tangent vectors at gauss points */
    int m;
    for ( m = 0 ; m < gl->gnumpts ; m++ )
      mat_mult(gl->gpolypart[m],e_info->x,e_info->sides[m],dim,ctrl,SDIM);
  }
  if ( needs & NEED_WINGS )
  { kb_error(1576,
     "Can't do Lagrange model with WINGS (needed for some method instance).\n",
        RECOVERABLE);
  }
  if ( needs & NEED_GAUSS )
     mat_mult(gl->gpoly,e_info->x,e_info->gauss_pt,gl->gnumpts,ctrl,SDIM);
} // end q_edge_setup_lagrange()

/*******************************************************************
*
*  function: string_facet_error()
*
*  purpose:  report a facet method used in the string model, where a facet 
*            is an arbitrary loop of edges without a surface to integrate on.
*            No error if there is no such method, since quantity_attribute()
*            does setup with needs 0 before looking for methods.
*/

static void string_facet_error(facet_id f_id, int needs)
{ struct element *e_ptr = elptr(f_id);
  int *f_meth = (int*)((char*)e_ptr + EXTRAS(FACET)[web.meth_attr[FACET]].offset);
  int global_count = global_meth_inst_count[FACET];
  char *name = NULL;
  int k;

  for ( k = 0 ; k < global_count + (int)e_ptr->method_count ; k++ )
  { struct method_instance *mi = METH_INSTANCE( k < global_count ? 
         global_meth_inst[FACET][k] : abs(f_meth[k-global_count]) );
    if ( (mi->flags & Q_DOTHIS) && (mi->type == FACET) )
    { name = basic_gen_methods[mi->gen_method].name;
      break;
    }
  }
  if ( !name && !needs ) return;
  sprintf(errmsg,
    "Method %s is for facets, so it cannot be used in the STRING model.\n",
       name ? name : "unknown");
  kb_error(5996,errmsg,RECOVERABLE);
} // end string_facet_error()

/*******************************************************************
*
*  function: q_facet_setup()
* 
*  purpose:  calculate facet attributes needed for quantities.
*/

void q_facet_setup(
  struct linsys *S,
  struct qinfo *f_info,
  int needs  /* particular setup needs for current mode */
)
{ facetedge_id fe_id;
  int i,j;

  f_info->S = S;
  if ( web.representation == STRING )
  { string_facet_error(f_info->id,needs);
    return;
  }
  if ( web.modeltype == QUADRATIC ) 
  { q_facet_setup_q (f_info,needs); return; }
  if ( web.modeltype == LAGRANGE )  
  { q_facet_setup_lagrange(f_info,needs); return;}

  /* W A R N I N G */
  /* Be sure to place all data consistently for all methods !!! */

  f_info->vcount = web.dimension+1;
  if ( web.representation == SIMPLEX )
  { vertex_id *vv = get_facet_vertices(f_info->id);
    for ( i = 0 ; i <= web.dimension ; i++ )
    { REAL *x = get_coord(vv[i]);
      f_info->v[i] = vv[i];
      f_info->x[i] = f_info->xx[i];
      for ( j = 0 ; j < SDIM ; j++ )
        f_info->x[i][j] = x[j];
    }
  }
  else
  { 
    fe_id = get_facet_fe(f_info->id);
    if ( web.representation == SOAPFILM )
    { for ( i = 0 ; i < FACET_VERTS ; i++ )
        f_info->x[i] = f_info->xx[i];
      get_facet_verts(f_info->id,f_info->x,f_info->wraps);  /* in tail order */
      for ( i = 0 ; i < FACET_EDGES ; i++ )
      { 
        f_info->v[i] = get_fe_tailv(fe_id);
        fe_id = get_next_edge(fe_id);
      } 
    }
  }
 
  /* fan of sides from v0 */
  if ( needs & NEED_SIDE )
  { for ( i = 0 ; i < web.dimension ; i++ )
      for ( j = 0 ; j < SDIM ; j++ )
        f_info->sides[0][i][j] = f_info->x[i+1][j] - f_info->x[0][j];
  }

  if ( needs & NEED_NORMAL )
  { cross_prod(f_info->sides[0][0],f_info->sides[0][1],f_info->normal);
  }

  if ( needs & NEED_GAUSS )
    mat_mult(gpoly,f_info->x,f_info->gauss_pt,gauss2D_num,ctrl_num,SDIM);

  if ( needs & NEED_SURROUNDING_VERTICES )
  { // For soapfilm model, add outer vertices of neighbor facets.
    // Linear model only.  Error if missing neighbor facets.
    // Error if multiple neighbors.  Originally for Rabah Bouzidi.
    facetedge_id fe;
    REAL xx[MAXCOORD];
    f_info->vcount = 2*FACET_EDGES;  // 6 total
    fe = get_facet_fe(f_info->id);
    for ( i = 0 ; i < FACET_EDGES ; i++ )
    { edge_id e_id;
      facetedge_id ffe = get_next_facet(fe);
      if ( !valid_id(ffe) || equal_id(fe,ffe) )
      { sprintf(errmsg,"Facet %s missing neighbor needed for NEED_SURROUNDING_VERTICES method.\n",
             ELNAME(f_info->id));
        kb_error(4572,errmsg,RECOVERABLE);
      }
      if ( !equal_id(fe,get_next_facet(ffe)) )
      { sprintf(errmsg,"Facet %s has too many neighbors for NEED_SURROUNDING_VERTICES method.\n",
             ELNAME(f_info->id));
        kb_error(4579,errmsg,RECOVERABLE);
      }
      f_info->x[FACET_EDGES+i] = f_info->xx[FACET_EDGES+i];
      e_id = get_fe_edge(get_prev_edge(ffe));
      f_info->v[FACET_EDGES+i] = get_edge_tailv(e_id);
      get_edge_side(e_id,xx);
      for ( j = 0 ; j < SDIM ; j++ )
        f_info->x[FACET_EDGES+i][j] = f_info->x[i][j] - xx[j];
      fe = get_next_edge(fe);
    }
  } // end NEED_SURROUNDING_VERTICES

} // end q_facet_setup()

/*******************************************************************
*
*  function: q_facet_setup_q()
* 
*  purpose:  calculate facet attributes needed for quantities.
*                Quadratic model.
*/

void q_facet_setup_q(
  struct qinfo *f_info,
  int needs  /* particular setup needs for current mode */
)
{ facetedge_id fe_id;
  int i,m;

  /* W A R N I N G */
  /* Be sure to place all data consistently for all methods !!! */

  f_info->vcount = 6; 
  fe_id = get_facet_fe(f_info->id);
  for ( i = 0 ; i < FACET_EDGES ; i++ )
  { 
    f_info->v[2*i] = get_fe_tailv(fe_id);
    f_info->x[2*i] = f_info->xx[2*i];
    f_info->v[2*i+1] = get_fe_midv(fe_id);
    f_info->x[2*i+1] = f_info->xx[2*i+1];
    fe_id = get_next_edge(fe_id);
  } 
  get_facet_verts(f_info->id,f_info->x,f_info->wraps);  /* in tail order */

  /* tangents at gauss points */
  for ( m = 0 ; m < gauss2D_num ; m++ )
      mat_mult(gpolypartial[m],f_info->x,f_info->sides[m],
                   web.dimension,FACET_CTRL,SDIM);

  /* if ( needs & NEED_NORMAL ) */

  if ( needs & NEED_GAUSS )
     mat_mult(gpoly,f_info->x,f_info->gauss_pt,gauss2D_num,FACET_CTRL,SDIM);
} // end q_facet_setup_q()


/*******************************************************************
*
*  function: q_facet_setup_lagrange()
* 
*  purpose:  calculate facetedge attributes needed for quantities.
*                For Lagrange model.
*/

void q_facet_setup_lagrange(  
  struct qinfo *f_info,
  int needs  /* particular setup needs for current mode */
)
{ int i,j;
  int ctrl = web.skel[FACET].ctrlpts;
  int dim = web.dimension;
  struct gauss_lag *gl = &gauss_lagrange[dim][web.gauss2D_order];
  vertex_id *v;

  /* W A R N I N G */
  /* Be sure to place all data consistently for all methods !!! */

  f_info->vcount = ctrl;
  v = get_facet_vertices(f_info->id);
  if ( inverted(f_info->id) )  /* invert orientation of vertices */
    for ( j = 0 ; j <= web.lagrange_order ; j++ )
      for ( i = 0 ; i+j <= web.lagrange_order ; i++ )
      { f_info->v[j*(web.lagrange_order+1)-j*(j-1)/2+i] =
          v[i*(web.lagrange_order+1)-i*(i-1)/2+j];
        f_info->x[j*(web.lagrange_order+1)-j*(j-1)/2+i] = 
          f_info->xx[i*(web.lagrange_order+1)-i*(i-1)/2+j];
      }
  else 
    for ( i = 0 ; i < ctrl ; i++ )
    { f_info->v[i] = v[i];
      f_info->x[i] = f_info->xx[i];
    }
  get_facet_verts(f_info->id,f_info->x,f_info->wraps);  
  if ( needs & NEED_SIDE ) 
  { /* tangent vectors at gauss points */
    int m;
    for ( m = 0 ; m < gl->gnumpts ; m++ )
      mat_mult(gl->gpolypart[m],f_info->x,f_info->sides[m],dim,ctrl,SDIM);
  }
  /* always need gauss */
  mat_mult(gl->gpoly,f_info->x,f_info->gauss_pt,gl->gnumpts,ctrl,SDIM);

} // end q_facet_setup_lagrange()

/*******************************************************************
*
*  function: q_body_setup()
* 
*  purpose:  calculate body attributes needed for quantities.
*/

void q_body_setup(
  struct linsys *S,
  struct qinfo *b_info,
  int needs /* particular setup needs for current mode */
)
{
  (void)S; (void)b_info; (void)needs;
} // end q_body_setup()


/*******************************************************************
*
*  function: q_facetedge_setup()
* 
*  purpose:  calculate facetedge attributes needed for quantities.
*/

void q_facetedge_setup(
  struct linsys *S,
  struct qinfo *fe_info,
  int needs  /* particular setup needs for current mode */
)
{
  (void)S; (void)fe_info; (void)needs;
} // end q_facetedge_setup()

/*****************************************************************8
*
* functions: null_q_value(), null_q_grad(), null_q_hess()
*
* purpose: traps for undefined quantity methods.
*/

REAL null_q_value(struct qinfo *q_info)
{ sprintf(errmsg,"Method value function not implemented for %s.\n",
     basic_gen_methods[METH_INSTANCE(q_info->method)->gen_method].name);
  kb_error(1577,errmsg,RECOVERABLE);

  return 0.0;
} // end null_q_value()

REAL null_q_grad(struct qinfo *q_info)
{ sprintf(errmsg,"Method gradient function not implemented for %s.\n",
     basic_gen_methods[METH_INSTANCE(q_info->method)->gen_method].name);
  kb_error(1578,errmsg,RECOVERABLE);

  return 0.0;
} // end null_q_grad()

REAL null_q_hess(struct qinfo *q_info)
{ sprintf(errmsg,"Quantity hessian function not implemented for %s.\n",
     basic_gen_methods[METH_INSTANCE(q_info->method)->gen_method].name);
  kb_error(1579,errmsg,RECOVERABLE);

  return 0.0;
} // end null_q_hess()

/* handy for zeroing out gradient and hessian */
void zerohess(struct qinfo *q_info)
{ int m,i,j,k;
  for ( m = 0 ; m < q_info->vcount ; m++ )
     for ( j = 0 ; j < SDIM ; j++ ) 
        q_info->grad[m][j] = 0.0;
  for ( m = 0 ; m < q_info->vcount ; m++ )
    for ( i = 0 ; i < q_info->vcount ; i++ )
     for ( j = 0 ; j < SDIM ; j++ ) 
      for ( k = 0 ; k < SDIM ; k++ ) 
          q_info->hess[m][i][j][k] = 0.0;
} // end zerohess()

/*********************************************************************

     Phase space evolution - film with inertia.
     Coordinates represent position and velocity.

     Requested by Jeremy Ackerman

**********************************************************************/

/***********************************************************************
*
* function: ackerman_init()
*
* purpose: initial checks for inertial motion
*/

void ackerman_init(
  int mode,
  struct method_instance *mi
)
{ (void)mi;
  int sdim2=2*SDIM;
  if ( 2*SDIM > MAXCOORD )
     kb_error(1580,"ackerman method: Dimension too high for phase space motion.\n",RECOVERABLE);

  expand_attribute(VERTEX,V_COORD_ATTR,&sdim2);
  expand_attribute(VERTEX,V_OLDCOORD_ATTR,&sdim2);
  expand_attribute(VERTEX,V_FORCE_ATTR,&sdim2);
  expand_attribute(VERTEX,V_VELOCITY_ATTR,&sdim2);
  ackerman_flag = 1;

  if ( (mode == METHOD_GRADIENT) && !ackerman_inertia )
    ackerman_inertia = (REAL*)mycalloc(web.skel[VERTEX].max_ord+1,sizeof(REAL));
} // end ackerman_init()

/***********************************************************************
*
* function: ackerman_energy()
*
* purpose: dummy energy
*/

REAL ackerman_energy(struct qinfo *v_info)
{ (void)v_info;
  return 0.0;
}

/***********************************************************************
*
* function: ackerman_forces()
*  
* purpose: mark vertex as having inertia. Its force becomes acceleration
*          in ackerman_motion(), when all forces are known.
*/

REAL ackerman_forces(struct qinfo *v_info)
{ struct method_instance *mi = METH_INSTANCE(v_info->method);
  int j;

  for ( j = 0 ; j < MMAXQUANTS ; j++ )
    if ( (mi->quants[j] >= 0) && (GEN_QUANT(mi->quants[j])->flags & Q_ENERGY) )
      ackerman_inertia[ordinal(v_info->id)] = 
                   mi->modulus*GEN_QUANT(mi->quants[j])->modulus;
  return 0.0;
} // end ackerman_forces()

/***********************************************************************
*
* function: ackerman_project()
*
* purpose: keep only the part of the velocity coordinates that is along 
*          level set constraints and keeps fixed volumes and quantities.
*          Call before calc_lagrange() for the forces, as this one sets 
*          pressures also.
*/

void ackerman_project(void)
{ vertex_id v_id;
  int i,j;
  REAL optv[MAXOPTPARAM];

  if ( !ackerman_inertia ) return;

  FOR_ALL_VERTICES(v_id)
  { REAL *x = get_coord(v_id);
    ATTR attr = get_vattr(v_id);

    if ( (attr & (FIXED|BOUNDARY)) || (ackerman_inertia[ordinal(v_id)] == 0.0) )
    { for ( i = 0 ; i < SDIM ; i++ ) x[i+SDIM] = 0.0;
      continue;
    }
    if ( attr & CONSTRAINT )
    { conmap_t *conmap = get_v_constraint_map(v_id);
      struct constraint *con[MAXCONHIT];
      REAL perp[MAXCOORD];
      int oncount = 0;

      for ( j = 1 ; j <= (int)conmap[0] ; j++ )
        if ( (conmap[j] & CON_HIT_BIT) && (oncount < SDIM) )
          con[oncount++] = get_constraint(conmap[j]);
      if ( oncount )
      { constr_proj(TANGPROJ,oncount,con,x,x+SDIM,perp,NULL,NO_DETECT,v_id);
        for ( i = 0 ; i < SDIM ; i++ ) x[i+SDIM] -= perp[i];
      }
    }
  }

  if ( !fixed_constraint_flag || approx_curve_flag ) return;

  /* find multipliers for the velocity coordinates in place of the forces */
  FOR_ALL_VERTICES(v_id)
  { REAL *x = get_coord(v_id);
    REAL *velocity = get_velocity(v_id);
    for ( i = 0 ; i < SDIM ; i++ )
    { velocity[i+SDIM] = velocity[i];  /* save */
      velocity[i] = x[i+SDIM];
    }
  }
  for ( i = 0 ; i < optparamcount ; i++ )
  { optv[i] = optparam[i].velocity;
    optparam[i].velocity = 0.0;
  }
  calc_lagrange();
  FOR_ALL_VERTICES(v_id)
  { REAL *x = get_coord(v_id);
    REAL *velocity = get_velocity(v_id);
    volgrad *vgptr;

    for ( i = 0 ; i < SDIM ; i++ ) velocity[i] = velocity[i+SDIM];
    if ( (get_vattr(v_id) & (FIXED|BOUNDARY)) 
                || (ackerman_inertia[ordinal(v_id)] == 0.0) ) continue;
    for ( vgptr = get_vertex_vgrad(v_id) ; vgptr ; vgptr = vgptr->chain )
      if ( (vgptr->fixnum >= 0) && (vgptr->fixnum < fixed_constraint_flag) )
        for ( i = 0 ; i < SDIM ; i++ )
          x[i+SDIM] -= vpressures[vgptr->fixnum]*vgptr->velocity[i];
  }
  for ( i = 0 ; i < optparamcount ; i++ ) optparam[i].velocity = optv[i];

  /* to be calculated again for the forces */
  temp_free((char*)vpressures);  vpressures = NULL;
  temp_free((char*)rightside);  rightside = NULL;
  if ( !sparse_constraints_flag )
  { free_matrix(rleftside);
    rleftside = NULL;
  }
} // end ackerman_project()

/***********************************************************************
*
* function: ackerman_motion()
*
* purpose: turn velocities from forces into accelerations, and move 
*          coordinates by the velocity coordinates. Vertices without 
*          inertia keep the usual velocity.
*/

void ackerman_motion(void)
{ vertex_id v_id;
  int i;

  if ( !ackerman_flag ) return;
  FOR_ALL_VERTICES(v_id)
  { REAL *x = get_coord(v_id);
    REAL *velocity = get_velocity(v_id);
    REAL inertia = ackerman_inertia ? ackerman_inertia[ordinal(v_id)] : 0.0;

    if ( (get_vattr(v_id) & (FIXED|BOUNDARY)) || (inertia == 0.0) )
    { for ( i = 0 ; i < SDIM ; i++ ) velocity[i+SDIM] = 0.0;
      continue;
    }
    for ( i = 0 ; i < SDIM ; i++ )
    { velocity[i+SDIM] = inertia*velocity[i];
      velocity[i] = x[i+SDIM];
    }
  }
} // end ackerman_motion()

/************************************************************************
*
* function: add_vgrads_to_update()
*
* purpose: add method gradients to low rank update part of hessian.
*/

void add_vgrads_to_update(
  struct linsys *S
)
{ vertex_id v_id;

  FOR_ALL_VERTICES(v_id)
  { struct hess_verlist *v1 = get_vertex_vhead(v_id);
    struct volgrad *vgptr = get_vertex_vgrad(v_id);
    if ( v1->freedom == 0 ) continue;  /* fixed: no rows of its own */
	for ( ; vgptr ; vgptr = vgptr->chain )
	{ struct method_instance *mi;
	  int j;
	  if ( !(vgptr->qnum & METHBASE ) ) continue;
	  mi = METH_INSTANCE(vgptr->qnum - METHBASE);
      if ( v1->proj )
      { REAL tempvec[MAXCOORD];
        vec_mat_mul(vgptr->grad,v1->proj,tempvec,SDIM,v1->freedom);
        for ( j = 0 ; j < v1->freedom ; j++ )
            S->low_rank_vectors[mi->global_low_rank][v1->rownum+j]
                        += tempvec[j];
       }
       else
       { for ( j = 0 ; j < SDIM ; j++ )
           S->low_rank_vectors[mi->global_low_rank][v1->rownum+j]
              += vgptr->grad[j];
       }
     }
   }
} // end add_vgrads_to_update()


