#ifndef PARAMETERS_H
#define PARAMETERS_H

#include <deal.II/base/parameter_handler.h>

/**
 * This class declares all parameters, which can be specified in the parameter
 * file. The subsection abut preCICE configurations is directly interlinked
 * to the Adapter class.
 */
namespace Parameters
{
  using namespace dealii;
  /**
   * @brief Time: Specifies simulation time properties
   */
  struct Time
  {
	  //These are just default values. They can be overriden via the precice-parameters.prm input file. 
    double      end_time        = 1.0; 
    double      delta_t         = 0.001; 
    int         output_interval = 1; //write results every `output_interval` timesteps
    std::string output_folder   = "";


    void
    add_output_parameters(ParameterHandler &prm_precice);
  };

  /**
   * @brief The System struct keeps material properties and body force contributions
   */
  
//Comment out everything that's specific to the elasticity solver example
  /*
  
  struct System
  {
    double               nu     = 0.3;
    double               mu     = 1538462;
    double               lambda = -1;
    double               rho    = 1000;
    Tensor<1, 3, double> body_force;

    void
    add_output_parameters(ParameterHandler &prm_precice);
  };
  */

  /**
   * @brief LinearSolver: Specifies linear solver properties
   */
  /*
  struct Solver
  {
    std::string  model              = "linear";
    std::string  type_lin           = "Direct";
    double       tol_lin            = 1e-6;
    double       max_iterations_lin = 1;
    unsigned int max_iterations_NR  = 10;
    double       tol_f              = 1e-9;
    double       tol_u              = 1e-6;

    void
    add_output_parameters(ParameterHandler &prm_precice);
  };
  */


  /**
   * @brief Discretization: Specifies parameters for time integration by a
   *        theta scheme and polynomial degree of the FE system
   */
   /*
  struct Discretization
  {
    unsigned int poly_degree = 3;
    // For the linear elastic model (theta-scheme)
    double theta = 0.5;
    // For the nonlinear elastic model (Newmark)
    double beta  = 0.25;
    double gamma = 0.5;

    void
    add_output_parameters(ParameterHandler &prm_precice);
  };
   */

  /**
   * @brief PreciceAdapterConfiguration: Specifies preCICE related information.
   *        A lot of these information need to be consistent with the
   *        precice-config.xml file.
   */
  struct PreciceAdapterConfiguration
  {
    //These are only default values
    std::string config_file      = "precice-config.xml";
    std::string participant_name = "FEMFFUSION";
    std::string mesh_name        = "FF-Mesh";
    std::string read_data_name   = "Temperature";	
    std::string write_data_name  = "PowerShape";
	//Add a config variable to determine if FEMFFUSION needs to read the temperature
	std::string		read_data_flag = "false"; 
	//Add the parameters for a reactivity insertion with feedback
	double t_start = 0.0;
	double t_end = 0.1; 
	double rho_perturbation = 0.0;
	double Tref = 1087.0; //Reference temperature for computing XS perturbation
	std::string  step_insertion_flag = "false";
	
    //Add a flag for whether or not to do cell-based coupling? 
	
    //bool        data_consistent  = true;

    void
    add_output_parameters(ParameterHandler &prm_precice);
  };

  //Leave only Time and PreciceAdapterConfiguration. Everything else should be handled as normal by FEMFFUSION
  struct AllParameters : //public Solver,
                         //public Discretization,
                         //public System,
                         public Time,
                         public PreciceAdapterConfiguration

  {
    AllParameters(const std::string &input_file);
  };
} // namespace Parameters

#endif // PARAMETERS_H
