#' Model construction, estimation, and reporting helpers
#'
#' The fitting functions construct a model from free coordinates, a sequence
#' of parameter transformations, and one or more contributions to a scalar
#' objective. These routines implement the individual steps. The model help
#' pages describe the arguments accepted by the user-facing functions.
#'
#' @details
#' For a transformation \eqn{z=t(x)}, its Jacobian \eqn{J} maps a parameter
#' direction \eqn{u} to \eqn{Ju}. The reverse operation sends an incoming
#' gradient \eqn{b} to \eqn{J^\top b}{J' b}. The optimizer adds the criterion
#' contributions, propagates their derivatives to free coordinates, and uses
#' the specified manifold to obtain a feasible search direction.
#' The low-level routines require the parameter indices and control structures
#' assembled by the fitting functions.
#'
#' @seealso \code{\link{lca}}, \code{\link{lcfa}}, \code{\link{lefa}},
#'   \code{\link{hessian}}, \code{\link{jacobian}}
#' @name latent-internal
#' @keywords internal
#' @aliases allnumeric apply_model_lca apply_model_lpoly approx_Hinv approx_inv as_lefa
#' @aliases as_multistage_llca asymptotic_elliptical asymptotic_general
#' @aliases asymptotic_normal asymptotic_poly bayes1 bayes2 bayes3 bayes4 block_diag
#' @aliases CFA check_fit_lrotate check_lambda_lrotate check_mvgaussian
#' @aliases check_mvmultinomial check_oblique_lrotate check_poblq_arguments_lrotate
#' @aliases check_psi_lrotate check_rotation_dots_lrotate check_rotation_lrotate
#' @aliases collect_latent_models_multistep combine_est_ci combine_est_se commutation
#' @aliases complement_target_weights_lrotate composite_poly_scores
#' @aliases compute_se_latscores compute_se_lmean compute_se_lmvnorm
#' @aliases compute_se_lpearson compute_se_lpoly compute_se_lpoly_one_step
#' @aliases compute_se_lpoly_two_step compute_se_lyule conditional_vcov_multistage
#' @aliases constraints_beta_lca constraints_gaussian_lca constraints_lcfa
#' @aliases constraints_lmean constraints_lmvnorm constraints_lpearson
#' @aliases constraints_lpoly constraints_lrotate constraints_lyule
#' @aliases constraints_multinomial_lca constraints_mvgaussian_lca count
#' @aliases create_estimators create_init create_latscores_dataList
#' @aliases create_latscores_modelInfo create_lca_dataList create_lca_model
#' @aliases create_lca_modelInfo create_lcfa_data_param create_lcfa_dataList
#' @aliases create_lcfa_model create_lcfa_modelInfo create_lefa_model
#' @aliases create_lmean_data_param create_lmean_dataList create_lmean_model
#' @aliases create_lmean_modelInfo create_lmvnorm_data_param create_lmvnorm_dataList
#' @aliases create_lmvnorm_model create_lmvnorm_modelInfo create_lmvnorm_patterns
#' @aliases create_lpearson_data_param create_lpearson_dataList create_lpearson_model
#' @aliases create_lpearson_modelInfo create_lpoly_data_param create_lpoly_dataList
#' @aliases create_lpoly_model create_lpoly_modelInfo create_lrotate_data_param
#' @aliases create_lrotate_dataList create_lrotate_dataList_fit
#' @aliases create_lrotate_dataList_matrices create_lrotate_model
#' @aliases create_lrotate_modelInfo create_lrotate_source_model
#' @aliases create_lyule_data_param create_lyule_dataList create_lyule_model
#' @aliases create_lyule_modelInfo create_manifolds create_parameters create_transforms
#' @aliases create_xlsx cudeck custom_init_param duplication dxt effects_coding
#' @aliases estimate_lcfa_sample_statistics estimators_lcfa estimators_lmean
#' @aliases estimators_lmvnorm estimators_lpearson estimators_lpoly estimators_lrotate
#' @aliases estimators_lyule expand_llca_models extract_cov_pairs
#' @aliases extract_item_names_lavaan extract_lcfa_group_data extract_unique_values
#' @aliases f_dwls f_minres f_ml fill_in fit_latscores fit_lefa_cfa fit_lefa_rotation
#' @aliases fit_lmean fit_lmvnorm fit_lpearson fit_lpoly fit_lrotate fit_lyule
#' @aliases fixed_values_indices flatten_matrix_list_multistep fpoly fpoly2 g_dwls
#' @aliases g_minres g_ml gaussloglik get_dconstr get_df get_dgrad get_f get_grad
#' @aliases get_hess get_jacob get_rhess get_vcov getmodel_fromlavaan gLRhat gPRhat
#' @aliases grad_comp grid_search groot_ml group_connected_pairs group_dots_lrotate
#' @aliases group_lists_by_sublists group_names_lrotate guRhat gURhat
#' @aliases identity_matrix_lrotate identity_psi_lrotate
#' @aliases immediate_previous_model_multistage immediate_previous_model_multistep
#' @aliases initial_lmvnorm_covariance initial_vcov_multistep
#' @aliases insert_multistep_estimates insert_object insert_partial_object
#' @aliases insert_symmetric_model_lpoly invert_hessian_latent
#' @aliases invert_information_matrix is_ancestor_multistage is_ancestor_multistep
#' @aliases joint_frequency_table latscores_weights lca_bakk_kuha lca_control lca_ml
#' @aliases lcfa_control lcfa_diagonal_weights lcfa_direct_h1 lcfa_fit_components
#' @aliases lcfa_fit_matrix lcfa_group_display_labels lcfa_group_rows
#' @aliases lcfa_independence_loglik lcfa_lavaan_sample_thresholds
#' @aliases lcfa_order_thresholds lcfa_parameter_table lcfa_residuals
#' @aliases lcfa_structural_regressions lcfa_threshold_items lefa_estimator_label
#' @aliases lefa_parameter_table lefa_rotated_block_names lefa_rotated_parameters
#' @aliases lefa_rotation_block_names lefa_source_lcfa lmean_control lmvnorm_control
#' @aliases lmvnorm_loglik_by_group lpearson_control lpoly_control lrotate_control
#' @aliases lyap_sym lyule_control make_dense_lavaan make_design_matrix
#' @aliases make_lowerdiag_lavaan make_patterns make_positive_definite_lmvnorm
#' @aliases manifolds_lcfa manifolds_lmean manifolds_lmvnorm manifolds_lpearson
#' @aliases manifolds_lpoly manifolds_lrotate manifolds_lyule model_gaussian_lca
#' @aliases model_lcfa model_lmean model_lmvnorm model_lpearson model_lpoly
#' @aliases model_lrotate model_lyule model_multinomial_lca model_mvgaussian_lca
#' @aliases move_intercept multistage_models multistep_models mytest
#' @aliases normalize_control_moments normalize_lcfa_group_input
#' @aliases normalize_lcfa_sample_mean normalize_lcfa_sample_nobs normalize_lcfa_se
#' @aliases normalize_lmvnorm_se normalize_lmvnorm_variables objects_gaussian_lca
#' @aliases objects_multinomial_lca objects_mvgaussian_lca oblq opt opt_error optimizer
#' @aliases orth parse_lca_dependencies plot_axis_labels plot_lca_coefficients
#' @aliases plot_multinomial_legends plot_panel_layout plot_response_levels poblq
#' @aliases poly_deriv polyfast prepare_lcfa_sample_covariance previous_models_lcfa
#' @aliases print_lcfa_message print_lmean_message print_lmvnorm_message
#' @aliases print_lpearson_message print_lpoly_message real_sqrtmat
#' @aliases refresh_start_lrotate remove_previous_models_multistage
#' @aliases remove_previous_models_multistep reshape_lca_continuous
#' @aliases reshape_lca_multinomial resolve_projection_lrotate ridge roblq root_ml
#' @aliases rorth rotate_lefa rotation_component_dots_lrotate
#' @aliases rotation_components_lrotate rotation_defaults_lrotate
#' @aliases rotation_extra_lrotate rotation_indices_lrotate rotation_matrix_lrotate
#' @aliases rotation_names_lrotate rotation_parameters_lrotate rpoblq sample_lpearson
#' @aliases sample_vcov_blocks_multistep soft split_dots_lefa standard_errors_from_vcov
#' @aliases standardize_lcfa_raw_data start_beta_lca start_gaussian_lca start_lcfa
#' @aliases start_lmean start_lmvnorm start_lpearson start_lpoly start_lrotate
#' @aliases start_lyule start_multinomial_lca start_mvgaussian_lca
#' @aliases stored_sample_vcov_lcfa stored_vcov_multistep trans_depends
#' @aliases transformations_gaussian_lca transformations_lcfa transformations_lmean
#' @aliases transformations_lmvnorm transformations_lpearson transformations_lpoly
#' @aliases transformations_lrotate transformations_lyule
#' @aliases transformations_multinomial_lca transformations_mvgaussian_lca
#' @aliases unique_latent_models_multistage unique_latent_models_multistep
#' @aliases unrestricted_lcfa_multistep unrestricted_model_multistage
#' @aliases unrestricted_model_multistep unwrap_lcfa_group_input
#' @aliases update_rotation_lrotate validate_covariance_matrix
#' @aliases validate_lcfa_sample_covariance yuan yule_cor_full_rcpp
NULL
