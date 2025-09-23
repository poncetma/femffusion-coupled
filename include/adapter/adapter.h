#ifndef ADAPTER_H
#define ADAPTER_H

#include <deal.II/base/exceptions.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe.h>
#include <deal.II/fe/mapping_q1.h>
//#include <deal.II/fe/mapping_q_generic.h>

//#include "./dof_tools_extension.h" //Shouldn't need this anymore
#include "./time_handler.h"

#include <precice/precice.hpp>
//#include "../precice/precice.hpp"

//include block vector typedefs  
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/petsc_block_vector.h>

namespace Adapter
{
  using namespace dealii;

  /**
   * The Adapter class keeps all functionalities to couple deal.II to other
   * solvers with preCICE i.e. data structures are set up, necessary information
   * is passed to preCICE etc.
   */
  template <int dim, typename VectorType, typename ParameterClass>
  class Adapter
  {
  public:
    /**
     * @brief      Constructor, which sets up the precice Participant
     *
     * @param[in]  parameters Parameter class, which hold the data specified
     *             in the parameters.prm file
     * @param[in]  deal_boundary_interface_id Boundary ID of the triangulation,
     *             which is associated with the coupling interface.
     */
    Adapter(const ParameterClass &parameters);
			//No longer expect a boundary interface
            //const unsigned int    deal_boundary_interface_id);

    /**
     * @brief      Initializes preCICE and passes all relevant data to preCICE
     *
     * @param[in]  dof_handler Initialized dof_handler
     * @param[in]  deal_to_precice Data, which should be given to preCICE and
     *             exchanged with other participants. Wether this data is
     *             required already in the beginning depends on your
     *             individual configuration and preCICE determines it
     *             automatically. In many cases, this data will just represent
     *             your initial condition.
     * @param[in]  relative_read_time Time associated to the coupling data
     *             received from preCICE and stored in \p precice_to_deal.
     *             See also precice::Participant::readData
     * @param[out] precice_to_deal Data, which is received from preCICE/ from
     *             other participants. Wether this data is useful already in
     *             the beginning depends on your individual configuration and
     *             preCICE determines it automatically. In many cases, this
     *             data will just represent the initial condition of other
     *             participants.
     *
     */
    void
    initialize(const DoFHandler<dim> &dof_handler,
               const VectorType &     deal_to_precice,
			   const std::vector<double> & interface_cell_positions //added this to give the option of cell based mapping
			   );

    /**
     * @brief Fetches the read data from preCICE for the next time-step
     *
     * @param[in]  relative_read_time Time associated to the coupling data
     *             received from preCICE and stored in \p precice_to_deal.
     *             See also precice::Participant::readData
     * @param[out] precice_to_deal Same data as in @p initialize_precice() i.e.
     *             data, which is received from preCICE/other participants
     *             after each time step and exchanged with other participants.
     */
	
    void
    read_data(double relative_read_time, VectorType &precice_to_deal);
    
    /**
     * @brief      Advances preCICE after every timestep, converts data formats
     *             between preCICE and dealii
     *
     * @param[in]  deal_to_precice Same data as in @p initialize_precice() i.e.
     *             data, which should be given to preCICE after each time step
     *             and exchanged with other participants.
     * @param[in]  computed_timestep_length Length of the timestep used by
     *             the solver.
     */
    void
    advance(const VectorType &deal_to_precice,
            const double      computed_timestep_length);

    /**
     * @brief      Saves current state of time dependent variables in case of an
     *             implicit coupling
     *
     * @param[in]  state_variables Vector containing all variables to store as
     *             reference
     *
     * @note       This function only makes sense, if it is used with
     *             @p reload_old_state_if_required. Therefore, the order, in which the
     *             variables are passed into the vector must be the same for
     *             both functions.
     * @note       The absolute time has no impact on the computation, but on the output.
     *             Therefore, we call here in the @p Time class a method to store the
     *             current time and reload it later. This is necessary, in
     *             case your solver is subcycling.
     */
    void
    save_current_state_if_required(
	  const std::vector<PETScWrappers::MPI::BlockVector *> &state_variables, 
	  const std::vector<std::vector<PETScWrappers::MPI::Vector> *> &state_variables_2,
	  //const std::vector<VectorType *> &state_variables,	  
      Time &                           time_class);

    /**
     * @brief      Reloads the previously stored variables in case of an implicit
     *             coupling. The current implementation supports subcycling,
     *             i.e. previously refers o the last time
     *             @p save_current_state_if_required() has been called.
     *
     * @param[out] state_variables Vector containing all variables to reload
     *             as reference
     *
     * @note       This function only makes sense, if the state variables have been
     *             stored by calling @p save_current_state_if_required. Therefore,
     *             the order, in which the variables are passed into the
     *             vector must be the same for both functions.
     */
    void
    reload_old_state_if_required(
	  std::vector<PETScWrappers::MPI::BlockVector *> &state_variables, 
	  std::vector<std::vector<PETScWrappers::MPI::Vector> *> &state_variables_2,
	  //std::vector<VectorType *> &state_variables,
      Time &                     time_class);

    /**
     * @brief public precice Participant
     */

    precice::Participant precice;

    // Boundary ID of the deal.II mesh, associated with the coupling
    // interface. The variable is public and should be used during grid
    // generation, but is also involved during system assembly. The only thing,
    // one needs to make sure is, that this ID is not given to another part of
    // the boundary e.g. clamped one.
    
	//Again, don't need this anymore
	//const unsigned int deal_boundary_interface_id;
	
	//add the flag (string) for whether or not to read the temperature field 
	std::string read_data_flag;
	//add the rest of the new parameters
	double t_start;
	double t_end;
	double rho_perturbation;
	double Tref;
	std::string step_insertion_flag;

  private:
    // preCICE related initializations
    // These variables are specified and read from the parameter file
    const std::string mesh_name;
    const std::string read_data_name;
    const std::string write_data_name;
	

    // To be adjusted for MPI parallelized codes
    static constexpr unsigned int this_mpi_process = 0;
    static constexpr unsigned int n_mpi_processes  = 1;

    // These IDs are given by preCICE during initialization
    int n_interface_nodes;
	int n_interface_cells;

    // Dof IndexSets of the global deal.II vectors, containing relevant
    // coupling dof indices
    IndexSet coupling_dofs_x_comp;
    IndexSet coupling_dofs_y_comp;
    IndexSet coupling_dofs_z_comp;
	//Have to change these to std::vector<bool> type in case of old deal.II version——deal with this below
	

    // Data containers which are passed to preCICE in an appropriate preCICE
    // specific format
    std::vector<int>    interface_nodes_ids;
    std::vector<double> read_data_buffer;
    std::vector<double> write_data_buffer;

    // Container to store time dependent data in case of an implicit coupling
	std::vector<PETScWrappers::MPI::BlockVector> old_state_data;
	std::vector<std::vector<PETScWrappers::MPI::Vector>> old_state_data_2;
	//std::vector<VectorType> old_state_data;
	
    double                  old_time_value;
	
	//A boolean to decide if one should convert the interface nodes locations to metres, or not. 
	bool units_metres = true; 

    /**
     * @brief format_deal_to_precice Formats a global deal.II vector of type
     *        VectorType to a std::vector for preCICE. This functions is only
     *        used internally in the class and should not be called in the
     *        solver.
     *
     * @param[in] deal_to_precice Global deal.II vector of VectorType. The
     *            result (preCICE specific vector) is stored in the class in
     *            the variable 'write_data_buffer'.
     *
     * @note  The order, in which preCICE obtains data from the solver, needs
     *        to be consistent with the order of the initially passed vertices
     *        coordinates.
     */
    void
    format_deal_to_precice(const VectorType &deal_to_precice);

    /**
     * @brief format_precice_to_deal Takes the std::vector obtained by preCICE
     *        in 'read_data_buffer' and inserts the values to the right position
     *        in the global deal.II vector of size n_global_dofs. This is the
     *        opposite functionality as @p foramt_precice_to_deal(). This
     *        functions is only used internally in the class and should not
     *        be called in the solver.
     *
     * @param[out] precice_to_deal Global deal.II vector of VectorType and
     *             size n_global_dofs.
     *
     * @note  The order, in which preCICE obtains data from the solver, needs
     *        to be consistent with the order of the initially passed vertices
     *        coordinates.
     */
	 
    void
    format_precice_to_deal(VectorType &precice_to_deal) const;
	
  };


  template <int dim, typename VectorType, typename ParameterClass>
  Adapter<dim, VectorType, ParameterClass>::Adapter(
    const ParameterClass &parameters)
    //const unsigned int    deal_boundary_interface_id) //get rid of this
    : precice(parameters.participant_name,
              parameters.config_file,
              this_mpi_process,
              n_mpi_processes)
    //, deal_boundary_interface_id(deal_boundary_interface_id) and this
    , read_data_flag(parameters.read_data_flag) //But add this
	//and add the rest of the new parameters
	, t_start(parameters.t_start)
	, t_end(parameters.t_end)
	, rho_perturbation(parameters.rho_perturbation)
	, Tref(parameters.Tref)
	, step_insertion_flag(parameters.step_insertion_flag) //But add this
	, mesh_name(parameters.mesh_name)
    , read_data_name(parameters.read_data_name)
    , write_data_name(parameters.write_data_name)
	
    
  {}



  template <int dim, typename VectorType, typename ParameterClass>
  void
  Adapter<dim, VectorType, ParameterClass>::initialize(
    const DoFHandler<dim> &dof_handler,
    const VectorType &     deal_to_precice,
	const std::vector<double> & interface_cell_positions
	)
  {
    AssertThrow(
      dim == precice.getMeshDimensions(mesh_name),
      ExcMessage("The dimension of your solver needs to be consistent with the "
                 "dimension specified in your precice-config file. In case you "
                 "run one of the tutorials, the dimension can be specified via "
                 "cmake -D DIM=dim ."));

    AssertThrow(dim > 1, ExcNotImplemented());

    // get the number of interface nodes from deal.II
    // Therefore, we extract one component of the vector valued dofs and store
    // them in an IndexSet
    
	//Your services are no longer required
	//std::set<types::boundary_id> couplingBoundary{deal_boundary_interface_id}; 
    
	// Return by value for newer deal.II versions
#if DEAL_II_VERSION_GTE(9, 3, 0)
	//IndexSet coupling_dofs_x_comp;
    //IndexSet coupling_dofs_y_comp;
    //IndexSet coupling_dofs_z_comp;

    auto get_component_dofs = [&](const int component) { //component just means the x,y,or z dimension (0,1,2)
      const FEValuesExtractors::Scalar component_dofs(component);
      //return DoFTools::extract_boundary_dofs( //change the function to cover the whole domain instead of just the boundary
	  return DoFTools::extract_dofs( 
        dof_handler,
        dof_handler.get_fe().component_mask(component_dofs) );
        //couplingBoundary); //Don't need this anymore
    };
    coupling_dofs_x_comp = get_component_dofs(0);
    coupling_dofs_y_comp = get_component_dofs(1);
    if (dim == 3)
      coupling_dofs_z_comp = get_component_dofs(2);

#else //It doesn't matter what code goes here if the deal.II version is >= 9.3.0: the compiler won't even see it!
    // Return by argument for older deal.II versions
		
	//std::vector<bool> coupling_dofs_x_comp;
    //std::vector<bool> coupling_dofs_y_comp;
    //std::vector<bool> coupling_dofs_z_comp;

    auto get_component_dofs = [&](const int component, auto &dof_index_set) {
      const FEValuesExtractors::Scalar component_dofs(component);
      //DoFTools::extract_boundary_dofs(dof_handler,
	  DoFTools::extract_dofs(
							dof_handler,
                            dof_handler.get_fe().component_mask(component_dofs),
							dof_index_set
							);
                            
                            //couplingBoundary);
    };
    get_component_dofs(0, coupling_dofs_x_comp);
    get_component_dofs(1, coupling_dofs_y_comp);
    if (dim == 3)
      get_component_dofs(2, coupling_dofs_z_comp);

#endif
    n_interface_nodes = coupling_dofs_x_comp.n_elements();	
	//should only count up the number of true elements
	/*
	int n_interface_nodes = 0;
	for (int i=0; i<coupling_dofs_x_comp.size(); i++)
	{
		if (coupling_dofs_x_comp[i] == true){
			n_interface_nodes++;
		}
	}
	*/
	//n_interface_nodes = coupling_dofs_x_comp.size(); //This is wrong
	
	n_interface_cells = dof_handler.get_triangulation().n_active_cells();

    std::cout << "\t Number of coupling nodes:     " << n_interface_nodes
              << std::endl;
			  
	std::cout << "\t Number of coupling cells:     " << n_interface_cells
              << std::endl;
	
	
    // Set up a vector to pass the node positions to preCICE. Each node is
    // specified once. One needs to specify in the precice-config.xml, whether
    // the data is vector valued or not.	
	
    std::vector<double> interface_nodes_positions(dim*n_interface_nodes); //data is listed as x0,y0,z0,x1,y1,z1... 

    // Set up the appropriate size of the data container needed for data
    // exchange. Here, we deal with a vector valued problem for read and write
    // data namely displacement and forces. Therefore, we need dim entries per
    // vertex
	
	//Let's change this since we are dealing with a scalar field——only need the buffers to be of size n_interface_nodes
    //write_data_buffer.resize(n_interface_nodes);    
	//read_data_buffer.resize(n_interface_nodes);
	//Also resize the buffers for cell based mapping
	write_data_buffer.resize(n_interface_cells);    
	read_data_buffer.resize(n_interface_cells);
	
    //interface_nodes_ids.resize(n_interface_nodes);
	interface_nodes_ids.resize(n_interface_cells); //swap this to match the number of active cell

    // get the coordinates of the interface nodes from deal.ii
    std::map<types::global_dof_index, Point<dim>> support_points;

    // We use here a simple Q1 mapping. In case one has more complex
    // geomtries, you might want to change this to a higher order mapping.
    // We only need to map the first component for a dim dimensional problem
    const FEValuesExtractors::Scalar dofs_x_direction(0);
	
    
	//DoFTools::map_boundary_dofs_to_support_points(
	//Now changed to use the standard Deal.II mapping over the whole domain
	DoFTools::map_dofs_to_support_points( 
      StaticMappingQ1<dim>::mapping,
      dof_handler,
      support_points,
	  //The point of using the dofs_x_direction is to only get one support point per DOF instead of 3
      dof_handler.get_fe().component_mask(dofs_x_direction) //is the mask parameter optional? The function sets a default ComponentMask() which I guess is empty
	  );
      //deal_boundary_interface_id); //not needed anymore

    // support_points contains now the coordinates of all dofs
    // in the next step, the relevant coordinates are extracted using the
    // IndexSet with the extracted coupling_dofs.

    // preCICE expects all data in the format [x0, y0, z0, x1, y1 ...]
    int node_position_counter = 0;	
	/*
	//since coupling_dofs_x_comp is now a list of booleans, have to convert this to indices.
	//I have to assume that the same order is kept.
	//for (auto element : coupling_dofs_x_comp)
	for (int j=0; j < coupling_dofs_x_comp.size(); j++)
    {	
		if (coupling_dofs_x_comp[j] == true) //if it's a True index, then count it among the interface nodes
		{
			for (int i = 0; i < dim; ++i)
			  interface_nodes_positions[node_position_counter * dim + i] = support_points[j][i];
		}
        ++node_position_counter;	
    }
	*/
    for (auto element : coupling_dofs_x_comp)
    {
		//support_points evidently contains the points as sub-'vectors'. 
		if (units_metres) {
			for (int i = 0; i < dim; ++i)
			  interface_nodes_positions[node_position_counter * dim + i] = 0.01*support_points[element][i];					
		}
		else {
			for (int i = 0; i < dim; ++i)
			  interface_nodes_positions[node_position_counter * dim + i] = support_points[element][i];					
		}
		
		++node_position_counter;

        
    }
	
	std::cout << "\t First few values of interface_nodes_positions vs interface_cell_positions: " 
	<< interface_nodes_positions[0] 
	<< ", "
	<< interface_cell_positions[0] 
	<< ", "
	<< interface_nodes_positions[1] 
	<< ", "
	<< interface_cell_positions[1] 
	<< ", "
	<< interface_nodes_positions[2] 
	<< ", "
	<< interface_cell_positions[2] 
	<< ", "
	<< interface_nodes_positions[3] 
	<< ", "
	<< interface_cell_positions[3] 
	<< ", "
	<< interface_nodes_positions[4] 
	<< ", "
	<< interface_cell_positions[4] 	
	<< std::endl;
	
	std::cout << "\t Min and max of interface_nodes_positions: "
	<< *std::min_element(interface_nodes_positions.begin(), interface_nodes_positions.end()) 
	<< ", "
	<< *std::max_element(interface_nodes_positions.begin(), interface_nodes_positions.end())
	<< std::endl;
	std::cout << "\t Min and max of interface_cell_positions: "
	<< *std::min_element(interface_cell_positions.begin(), interface_cell_positions.end()) 
	<< ", "
	<< *std::max_element(interface_cell_positions.begin(), interface_cell_positions.end())
	<< std::endl;
	
		

    // pass node coordinates to precice
    precice.setMeshVertices(mesh_name,
                            //interface_nodes_positions, //x0, y0, z0, x1, y1, z1 ...
							interface_cell_positions, //swap this in, and see if it works
                            interface_nodes_ids);

    // write initial writeData to preCICE if required
    if (precice.requiresInitialData())
      {
        // store initial write_data for precice in write_data_buffer
        //format_deal_to_precice(deal_to_precice);
		// switching to cell-based coupling, write to the buffer in a simplified way
		// without fancy indexing
		for (int i = 0; i < n_interface_cells; ++i)
		{
			write_data_buffer[i] = deal_to_precice[i];		
		}	  

        precice.writeData(mesh_name,
                          write_data_name,
                          interface_nodes_ids,
                          write_data_buffer);
      }

    // Initialize preCICE internally
    precice.initialize();
  }


  template <int dim, typename VectorType, typename ParameterClass>
  void
  Adapter<dim, VectorType, ParameterClass>::read_data(
    double      relative_read_time,
    VectorType &precice_to_deal)
  {
    // Here, we obtain data from another participant. Again, we insert the
    // data in our global vector by calling format_precice_to_deal
    precice.readData(mesh_name,
                     read_data_name,
                     interface_nodes_ids,
                     relative_read_time,
                     read_data_buffer);

    //format_precice_to_deal(precice_to_deal);
	// Again make the switch for cell-based coupling
	for (int i = 0; i < n_interface_cells; ++i)
    {
		precice_to_deal[i] = read_data_buffer[i];        
    }
  }



  template <int dim, typename VectorType, typename ParameterClass>
  void
  Adapter<dim, VectorType, ParameterClass>::advance(
    const VectorType &deal_to_precice,
    const double      computed_timestep_length)
  {
    // This is essentially the same as during initialization
    // We have already all IDs and just need to convert our obtained data to
    // the preCICE compatible 'write_data_buffer' vector, which is done in the
    // format_deal_to_precice function.
    
	//format_deal_to_precice(deal_to_precice); //this will be the field being passed to precice in the given solver
	//Again make the switch for cell-based coupling
	for (int i = 0; i < n_interface_cells; ++i)
	{
		write_data_buffer[i] = deal_to_precice[i];		
	}	  

    precice.writeData(mesh_name,
                      write_data_name,
                      interface_nodes_ids,
                      write_data_buffer);

    // Here, we need to specify the computed time step length and pass it to
    // preCICE
    precice.advance(computed_timestep_length);
  }



  template <int dim, typename VectorType, typename ParameterClass>
  void //This function has to change also for scalar fields, since there are no x,y,z components to the data being formatted
  Adapter<dim, VectorType, ParameterClass>::format_deal_to_precice(
    const VectorType &deal_to_precice)
  {
    // Assumption: x index is in the same position as y index in each IndexSet
    // In general, higher order support points in the element are first
    // ordered in the x component. An IndexSet for the first component might
    // look like this: [1] [3456] [11] for a 7th order 1d interface/2d cell.
    // Therefore, an index for the respective x component dof is not always
    // followed by an index on the same position for the y component

    auto x_comp = coupling_dofs_x_comp.begin();
    //auto y_comp = coupling_dofs_y_comp.begin();
    //auto z_comp = coupling_dofs_z_comp.begin();

    for (int i = 0; i < n_interface_nodes; ++i)
    {
		/*
        write_data_buffer[dim * i]       = deal_to_precice[*x_comp];
        write_data_buffer[(dim * i) + 1] = deal_to_precice[*y_comp];
        ++x_comp;
        ++y_comp;
        if (dim == 3)
          {
            write_data_buffer[(dim * i) + 2] = deal_to_precice[*z_comp];
            ++z_comp;
          }
		*/
		write_data_buffer[i]       = deal_to_precice[*x_comp];
		++x_comp;
    }	  
	
  }



  template <int dim, typename VectorType, typename ParameterClass>
  void
  Adapter<dim, VectorType, ParameterClass>::format_precice_to_deal(
    VectorType &precice_to_deal) const
  { //Once again, I can simplify this for scalar fields 
  
    // This is the opposite direction as above. See comment there.
    auto x_comp = coupling_dofs_x_comp.begin();
    //auto y_comp = coupling_dofs_y_comp.begin();
    //auto z_comp = coupling_dofs_z_comp.begin();

    for (int i = 0; i < n_interface_nodes; ++i)
      {
        //precice_to_deal[*x_comp] = read_data_buffer[dim * i];
		precice_to_deal[*x_comp] = read_data_buffer[i];
        //precice_to_deal[*y_comp] = read_data_buffer[(dim * i) + 1];
        ++x_comp;
        /*
		++y_comp;
        if (dim == 3)
          {
            precice_to_deal[*z_comp] = read_data_buffer[(dim * i) + 2];
            ++z_comp;
          }
		*/
      }
  }



  template <int dim, typename VectorType, typename ParameterClass>
  void
  Adapter<dim, VectorType, ParameterClass>::save_current_state_if_required(
    const std::vector<PETScWrappers::MPI::BlockVector *> &state_variables, 
	//const std::vector<VectorType *> &state_variables,
	const std::vector<std::vector<PETScWrappers::MPI::Vector> *> &state_variables_2,
    Time &                           time_class)
  {
    // First, we let preCICE check, whether we need to store the variables.
    // Then, the data is stored in the class
    if (precice.requiresWritingCheckpoint())
      {
        old_state_data.resize(state_variables.size());
		old_state_data_2.resize(state_variables_2.size());

        for (uint i = 0; i < state_variables.size(); ++i)
          old_state_data[i] = *(state_variables[i]);
	    for (uint i = 0; i < state_variables_2.size(); ++i)
          old_state_data_2[i] = *(state_variables_2[i]);

        old_time_value = time_class.current();
      }
  }



  template <int dim, typename VectorType, typename ParameterClass>
  void
  Adapter<dim, VectorType, ParameterClass>::reload_old_state_if_required(
    std::vector<PETScWrappers::MPI::BlockVector *> &state_variables, 
	std::vector<std::vector<PETScWrappers::MPI::Vector> *> &state_variables_2,
	//std::vector<VectorType *> &state_variables,
    Time &                     time_class)
  {
    // In case we need to reload a state, we just take the internally stored
    // data vectors and write then in to the input data
    if (precice.requiresReadingCheckpoint())
      {
        Assert(state_variables.size() == old_state_data.size(),
               ExcMessage(
                 "state_variables are not the same as previously saved."));

        for (uint i = 0; i < state_variables.size(); ++i)
          *(state_variables[i]) = old_state_data[i];
	    for (uint i = 0; i < state_variables_2.size(); ++i)
          *(state_variables_2[i]) = old_state_data_2[i];

        // Here, we expect the time class to offer an option to specify a
        // given time value.
        time_class.set_absolute_time(old_time_value);
      }
  }
} // namespace Adapter

#endif // ADAPTER_H
