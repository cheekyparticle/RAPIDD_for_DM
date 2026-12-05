#pragma once
#include <gsl/gsl_spline.h>

struct difcros_params { char * target; double Er; double mchi; double jchi; double v; char * Nucleon; double exposure; double delta; };

double difrate_SI_standard(double rho, int A, int Z, double fp, double fn, double mchi, double Er);
double total_difrate_isotope_dEr(int A, int Z, double rhochi, void * input_difcros);
double difrate_dER(double rhochi, void * input_difcros, double logenergy, char* model);
int nuclear_model_supports_target(char* NR_framework, char* target);
double difrate_dER_2(double rhochi, void * input_difcros, double energy, char* model);
double difrate_isotope_dEr_w(int A, int Z, double rhochi, void * input_difcros, int F_i, int F_j, gsl_interp_accel *ga, gsl_spline * gs, gsl_interp_accel *ga2, gsl_spline * gs2);
double difrate_isotope_v2_dEr_w(int A, int Z, double rhochi, void * input_difcros, int F_i, int F_j, gsl_interp_accel *ga, gsl_spline * gs);
double difrate_isotope_v0_dEr_w(int A, int Z, double rhochi, void * input_difcros, int F_i, int F_j, gsl_interp_accel *ga, gsl_spline * gs);

double difrate_dER_w(double rhochi, void * input_difcros, double logenergy, char* model, gsl_interp_accel *ga, gsl_spline * gs, gsl_interp_accel *ga2, gsl_spline * gs2);
double total_difrate_isotope_dEr_w(int A, int Z, double rhochi, void * input_difcros, gsl_interp_accel *ga, gsl_spline * gs, gsl_interp_accel *ga2, gsl_spline * gs2);
double difrate_dER_python(double rhochi, double mass, double logenergy, char* model, char* Target, char*ISO_switch, double delta);
double difrate_dER_python_2(double rhochi, double mass, double energy, char* model, char* Target, char*ISO_switch);

// DM-electron scattering
void set_electron_w2_sign(int sign);
int electron_w2_sign_value();
double dm_response_electron(int resp, double q, double dE, double mchi, double jchi, double m_e, double delta,
							double *R_v2);
double difrate_electron_dEr(int shell, int ik, double rhochi, double mchi, double jchi, double m_e, double delta);
int difrate_electron_dEr_resp(double rhochi, double mchi, double jchi, double m_e, double delta, int resp_mask,
							  double *k_out, double *E_out, double *rate_shell_out);
int difrate_electron_dEr_resp_target(int target, double rhochi, double mchi, double jchi, double m_e, double delta,
									 int resp_mask, double *k_out, double *E_out, double *rate_shell_out);
int difrate_electron_dEr_all(double rhochi, double mchi, double jchi, double m_e, double delta, double *k_out, double *E_out, double *rate_shell_out);
// DM-electron scattering in crystals (silicon, crystal_resp.c)
int crystal_unsupported_coeffs(int *ops_out);
int difrate_electron_crystal(int target, double rhochi, double mchi, double jchi, double m_e, double delta,
							 int screening, int parts, double *E_out, double *rate_out, double *rate_qedge_out);
int xenon10_bins(int *bins_out);
#define ER_ENERGY_ELECTRON 0   // XENON1T response at E_e + de-excitation photon (default)
#define ER_ENERGY_DEPOSITED 1  // XENON1T response at E_e + E_b
void set_er_energy_convention(int convention);
int er_energy_convention_value();
int difrate_dne_Xenon10(const double *E, const double *rate_shell, double *ne_out, double *dRdne_out,
						double *dRdne_shell_out);
int difrate_dS2_Xenon10(const double *E, const double *rate_shell, const char *exp_dir,
						double *S2_out, double *dRdS2_out, double *dRdS2_shell_out, double *signal_out, int *n_obs_out);
int difrate_dS2_Xenon1T(const double *E, const double *rate_shell, double mchi, const char *exp_dir,
						double *S2_out, double *dRdS2_out, double *signal_out, double *n_bkg_out, int *n_obs_out);
int difrate_dS2(const char *experiment, const double *E, const double *rate_shell, double mchi, const char *exp_dir,
				double *S2_out, double *dRdS2_out, double *dRdS2_shell_out, double *signal_out, double *n_bkg_out, int *n_obs_out);
#ifdef ER_VALIDATE_LEGACY_HALO
void set_legacy_halo_params(double vMP, double vesc, double vEarth_mod, double vSun_r, double vSun_phi,
							double vSun_theta, int day_bins);
#endif
