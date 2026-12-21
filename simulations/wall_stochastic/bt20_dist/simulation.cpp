#include "../../include/ctc_sim.h"

/*****************************************************
 * 
 * Simulation of a single CTC cluster in a 
 * microfluidic pipe (2D) with a 3x10^{-4} diameter
 *
 *****************************************************/

// Uses static variables because pointers to lambda don't capture
// https://stackoverflow.com/questions/28746744/passing-capturing-lambda-as-function-pointer
// See first (79+) comment (among others)
// To be refactored
static double flow_fluid_mu = 0.0, pipe_diameter = 0.0;
static double flow_pressure_drop = 0.0;

int main() {

	// Parameters
	LoadParameters ldp;
	
	// Load parameters that change during simulation	
	std::map <std::string, double> particle_parameters = ldp.load_parameter_map("parameters.txt");
	
	// Velocity field
	const bool needs_external_flow = true;

	// Overwrite the static variables
	pipe_diameter = particle_parameters.at("Pipe diameter");		
	flow_fluid_mu = particle_parameters.at("Viscosity of the fluid");	
	flow_pressure_drop = particle_parameters.at("Pressure drop");	

	// x component (uses static variables)
    auto vel_x = [](double x, double y) 
	{
   		return (flow_pressure_drop/(4*flow_fluid_mu)*
				(pipe_diameter*y-y*y));
    };
	
	// y component
	auto vel_y = [](double x, double y) { return 0.0; };

	// External initialization (realization #1)
	int ini_result = 1;
	while (ini_result != 0) 
	{
		std::ostringstream arg2;
		arg2 << std::scientific
		     << particle_parameters.at("Minimum allowable distance with wall");
		
		ini_result = std::system(("python3 make_initial.py " +
		    std::to_string(static_cast<int>(particle_parameters.at("Number of particles"))) + " " +
		    arg2.str()).c_str());
	}

	// Load initial configuration 
	std::vector<double> x_ini, y_ini;
	std::ifstream file("initial_cells.txt");
	double xi, yi;
	while (file >> xi >> yi) {
	    x_ini.push_back(xi);
	    y_ini.push_back(yi);
	}
	file.close();
	
	// API
	CTC_sim ctc_sim(vel_x, vel_y);

	// Time step
	double dt = particle_parameters.at("Time step");
	// Max simulation time
	size_t max_steps = static_cast<size_t>(particle_parameters.at("Maximum simulation time")/dt);
	// Data collection interval
	size_t collect_every = static_cast<size_t>(particle_parameters.at("Data collection interval")/dt);

	// Noise and time step
	ctc_sim.set_time_and_noise(dt, particle_parameters.at("Amplitude of noise"));
	// Set up the lift force coefficients
	ctc_sim.set_lift_force_coefficient(particle_parameters.at("Single cell lift coefficient"),
				particle_parameters.at("Cell cluster lift coefficient"));

	// Geometry and boundary conditions
	std::string x_type{"periodic"}, y_type{"walls"};
	ctc_sim.create_rectangular_enclosure(particle_parameters.at("Domain length x"), 
								particle_parameters.at("Pipe diameter"),
								particle_parameters.at("Domain center x"), 
								particle_parameters.at("Domain center y"));
	ctc_sim.set_mixed_boundary_conditions(x_type, y_type, 
					particle_parameters.at("Minimum allowable distance with wall"));
	ctc_sim.set_mixed_distances(x_type, "walls");

	// Initialize particles and bonds
	const std::string bond_type = "linear";
	ctc_sim.initialize_particles_from_list(particle_parameters.at("Number of particles"), 
			x_ini, y_ini, particle_parameters.at("Velocity magnitude"), 
			particle_parameters.at("Cell mass"));

	ctc_sim.install_bonds(particle_parameters.at("Bond normal stiffness"), 
						particle_parameters.at("Bond shear stiffness"),
						particle_parameters.at("Bond normal strength"),
						particle_parameters.at("Bond shear strength"),
						particle_parameters.at("Particle radius"),
						particle_parameters.at("Bond max gap"),
						particle_parameters.at("Max bond distance"), bond_type);

	ctc_sim.install_wall_bonds(particle_parameters.at("Wall bond normal stiffness"), 
						particle_parameters.at("Wall bond shear stiffness"),
						particle_parameters.at("Wall bond normal strength"),
						particle_parameters.at("Wall bond shear strength"),
						particle_parameters.at("Particle radius"),
						particle_parameters.at("Wall bond max gap"), 
						particle_parameters.at("Max wall bond distance"),
						particle_parameters.at("Wall bond formation probability"),
						{particle_parameters.at("Gaussian mean"), particle_parameters.at("Gaussian std")});

	// Create a vector to hold particle information
	std::vector<std::vector<double>> particle_info;
	// For a given particle: x pos, y pos, time, repetition
	std::vector<double> temp_info(4);

	// Create bonds file
	std::string fbond = "bonds.txt";
	std::ofstream bonds_file(fbond);
	if (!bonds_file)
	{
		std::cerr << "Error: Could not open bonds.txt for writing." << std::endl;
		return 1;
	}
	// And wall bonds
	std::string wall_fbond = "wall_bonds.txt";
	std::ofstream wall_bonds_file(wall_fbond);
	if (!wall_bonds_file)
	{
		std::cerr << "Error: Could not open wall_bonds.txt for writing." << std::endl;
		return 1;
	}

	// Accumulate bond failure codes across reps
	std::vector<int> all_bond_failures;
	std::vector<int> all_wall_bond_failures;

	// Loop to run the repetitions
	for (size_t ir = 0; ir < static_cast<size_t>(particle_parameters.at("Number of repetitions")); ++ir) 
	{
		
		// Obtain valid set of particle pointers and bond references for this repetition
		const std::vector<std::unique_ptr<Particle>>& particles = ctc_sim.get_particles();
		// Bond pair data 
		const auto& bond_pairs = ctc_sim.get_bonded_pairs_IDs();
		const auto& wall_bond_pairs = ctc_sim.get_wall_bonded_pairs_IDs();

		// Enforce boundary conditions
		ctc_sim.apply_mixed_boundary_conditions();
		
		// Collect the initial x, y coordinates of particles
		for (size_t ip = 0; ip < particles.size(); ++ip) 
		{
			temp_info.at(0) = particles.at(ip)->get_x_position();
			temp_info.at(1) = particles.at(ip)->get_y_position();
			temp_info.at(2) = static_cast<double>(0);
			temp_info.at(3) = static_cast<double>(ir);
			particle_info.push_back(temp_info);
		}
		// Save bonded pairs IDs to file as lower ID-higher ID
		for (const auto& bond : bond_pairs) 
		{
			bonds_file << bond << " " << 0 << " " << ir << "\n";
		}
		// Save wall bonded cells as particle_ID - wall
		for (const auto& bond : wall_bond_pairs) 
		{
			wall_bonds_file << bond << " " << 0 << " " << ir << "\n";
		}

		// Run the simulation from t = 1 to max_steps
		for (size_t it = 1; it <= max_steps; ++it) 
		{	
	
			// Align heading with neighboring cells
			ctc_sim.compute_average_heading(particle_parameters.at("Interaction radius"),
					needs_external_flow);
	
			// Update particle positions
			ctc_sim.propagate_particles(needs_external_flow);
	
			// Compute bond forces, check for failure, add contributions
			ctc_sim.process_bonds();			
	
		 	// Compute bond forces, check for failure, add contributions
			ctc_sim.process_wall_bonds();		

			// Save active bond count
			ctc_sim.track_bonds();

			// Lift force
			ctc_sim.add_lift_force(particle_parameters.at("Particle radius"),
				particle_parameters.at("Density of the fluid"),
				particle_parameters.at("Viscosity of the fluid"));

			// Update everything for this step
			ctc_sim.update_positions_and_headings();

			// Adjust positions to avoid overlap
			ctc_sim.remove_particle_overlaps(particle_parameters.at("Minimum allowable particle distance"));

			// Enforce boundary conditions
			ctc_sim.apply_mixed_boundary_conditions();

			// Collect x, y coordinates of particles for specific time step in each realization
			if ((it % collect_every == 0) || (it == max_steps)) {
				for (size_t ip = 0; ip < particles.size(); ++ip) {
					temp_info.at(0) = particles.at(ip)->get_x_position();
					temp_info.at(1) = particles.at(ip)->get_y_position();
					temp_info.at(2) = static_cast<double>(it);
					temp_info.at(3) = static_cast<double>(ir);
					particle_info.push_back(temp_info);
				}
				// Save bonded pairs IDs to file as lower ID-higher ID
				for (const auto& bond : bond_pairs) {
					bonds_file << bond << " " << it << " " << ir << "\n";
				}
				// Save wall bonded cells as particle_ID - wall
				for (const auto& bond : wall_bond_pairs) 
				{
					wall_bonds_file << bond << " " << it << " " << ir << "\n";
				}
			}


			// Install new bonds between cells and walls if any
			ctc_sim.reinstall_bonds(particle_parameters.at("Bond normal stiffness"), 
						particle_parameters.at("Bond shear stiffness"),
						particle_parameters.at("Bond normal strength"),
						particle_parameters.at("Bond shear strength"),
						particle_parameters.at("Particle radius"),
						particle_parameters.at("Bond max gap"));

			ctc_sim.reinstall_wall_bonds(particle_parameters.at("Wall bond normal stiffness"), 
						particle_parameters.at("Wall bond shear stiffness"),
						particle_parameters.at("Wall bond normal strength"),
						particle_parameters.at("Wall bond shear strength"),
						particle_parameters.at("Particle radius"),
						particle_parameters.at("Wall bond max gap"));
	
		}

		// Snapshot this realization's bond failure modes 
		for (const auto& batch : ctc_sim.get_failure_mode_data())
		{
			for (int code : batch)
			{
				all_bond_failures.push_back(code);
			}
		}
		for (const auto& batch : ctc_sim.get_wall_failure_mode_data())
		{
			for (int code : batch)
			{
				all_wall_bond_failures.push_back(code);
			}
		}

		// External initialization (realizations > 1)
		int ini_result = 1;
		while (ini_result != 0) 
		{
			std::ostringstream arg2;
			arg2 << std::scientific
			     << particle_parameters.at("Minimum allowable distance with wall");
			
			ini_result = std::system(("python3 make_initial.py " +
			    std::to_string(static_cast<int>(particle_parameters.at("Number of particles"))) + " " +
			    arg2.str()).c_str());
		}

		// Load initial configuration 
		x_ini.clear();
		y_ini.clear();
		file.clear();
		file.open("initial_cells.txt");
		while (file >> xi >> yi) 
		{
		    x_ini.push_back(xi);
		    y_ini.push_back(yi);
		}
		file.close();

		// Re-initialize positions and heading angles
		ctc_sim.reinitialize_particles_from_list(particle_parameters.at("Number of particles"), 
				x_ini, y_ini, particle_parameters.at("Velocity magnitude"), 
				particle_parameters.at("Cell mass"));
		
		// Reinstall bonds
		ctc_sim.install_bonds(particle_parameters.at("Bond normal stiffness"), 
						particle_parameters.at("Bond shear stiffness"),
						particle_parameters.at("Bond normal strength"),
						particle_parameters.at("Bond shear strength"),
						particle_parameters.at("Particle radius"),
						particle_parameters.at("Bond max gap"),
						particle_parameters.at("Max bond distance"), bond_type);
		ctc_sim.install_wall_bonds(particle_parameters.at("Wall bond normal stiffness"), 
						particle_parameters.at("Wall bond shear stiffness"),
						particle_parameters.at("Wall bond normal strength"),
						particle_parameters.at("Wall bond shear strength"),
						particle_parameters.at("Particle radius"),
						particle_parameters.at("Wall bond max gap"), 
						particle_parameters.at("Max wall bond distance"),
						particle_parameters.at("Wall bond formation probability"),
						{particle_parameters.at("Gaussian mean"), particle_parameters.at("Gaussian std")});
	}

	// Close bond files
	bonds_file.close();
	wall_bonds_file.close();

	// Bond failure modes: one code per failure event (0=tension, 1=shear, 2=distance)
	std::string ffl = "bond_failures.txt";
	std::ofstream wbf(ffl);
	for (int code : all_bond_failures){
		wbf << code << "\n";
	}
	wbf.close();
	// Same for wall bonds
	std::string wffl = "wall_bond_failures.txt";
	std::ofstream wwbf(wffl);
	for (int code : all_wall_bond_failures){
		wwbf << code << "\n";
	}
	wwbf.close();

	// Save the results to file
	std::string fpos = "results.txt";
	Easy_IO ctc_sim_io(fpos);
	ctc_sim_io.write_vector<double>({particle_info});
	
}
