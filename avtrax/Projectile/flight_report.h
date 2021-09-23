
#ifndef FLIGHT_REPORT_H
#define FLIGHT_REPORT_H

#include <map>

namespace avtrax {

	// ------------------------------------------------------------------------
	// Stores all the independent and dependent variables pertaining to a flight 
	// that can be collected experimentally. Used to describe results of 
	// both simulated and actual flights.
	// ------------------------------------------------------------------------

	struct flight_report {
		std::map<std::string, void*> variables_by_name;
		


		// --------------------------------------------------------------------------
		// Independent variables
		// --------------------------------------------------------------------------

		// Vector representing the mean velocity of wind during the flight
		Eigen::Vector3d wind_velocity = Eigen::Vector3d(0, 0, 0);	

		// Standard deviation of wind from the mean
		double wind_variability = 0;

		// Precise mass of projectile -- this varies for real flights or variable simulations
		double mass = 0;

		// Vector representing the orientation of the launching device
		Eigen::Vector3d launch_direction = Eigen::Vector3d(0, 0, 0);    

		// Latitude and longitude	
		Eigen::Vector2d launch_site = Eigen::Vector2d(0, 0);

		// Atmospheric pressure at launch device -- i.e., the beginning of the trajectory
		double barometric_pressure = 0;

		// Absolute (Kelvin) scale
		double temperature;

		// Relative humidity -- ratio of partial pressure of water vapor to vapor pressure of water at the same temperature.
		double humidity;


		// --------------------------------------------------------------------------
		// Dependent variables
		// --------------------------------------------------------------------------

		Eigen::Vector3d position_at_apogee = Eigen::Vector3d(0, 0, 0);
		
		double altitude_at_apogee() { return position_at_apogee.y(); }
		Eigen::Vector3d downrange_at_apogee()
		{
			Eigen::Vector3d d = position_at_apogee;
			d.y() = 0;
			return d;
		}

		double time_to_apogee = 0;
		double duration;             // From moment of first movement to contact with the ground

		void* get_variable_by_name(const std::string ident)
		{
			return variables_by_name[ident];
		}
	};
};

#endif