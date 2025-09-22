#ifndef AVTRAX_UTILITIES_HPP__
#define AVTRAX_UTILITIES_HPP__

// ----------------------------------------------------------------------------
// System utilities
// ----------------------------------------------------------------------------
#include <iostream>
#include <stdio.h>
#include <cmath>
#include <thread>

// ----------------------------------------------------------------------------
// OpenCV
// ----------------------------------------------------------------------------
#include <opencv2/core.hpp>
#include <opencv2/imgproc.hpp>
#include <opencv2/highgui.hpp>

// ----------------------------------------------------------------------------
// Eigen
// ----------------------------------------------------------------------------
#include <Eigen/Dense>

// ----------------------------------------------------------------------------
// Internal software utilities
// ----------------------------------------------------------------------------

#include "visualizer.hpp"
#include "integrator.hpp"
#include <corecrt_math_defines.h>
#include "avtrax_chart.hpp"

namespace avtrax {

	Eigen::Vector2d normalize_step_size(Eigen::Vector2d input)
	{
		// Ensure appropriate ordering of inequalities among components --
		// i.e., i[x] > i[y]
		if (abs(input.y()) > abs(input.x())) {
			Eigen::Vector2d reversed(input.y(), input.x());
			normalize_step_size(reversed);
		}
		double readjust = 1.0;
		double ascender = 1.0;
		if (input.x() < 0) {
			input.x() *= (double)-1.0;
			input.y() *= (double)-1.0;

			readjust *= (double)-1.0;
		}

		do {
			// Find order of magnitude of first component
			while (ascender < input.x()) {
				ascender *= (double)10.0;
			}

			// Apply
			input.x() = input.x() / ascender;
			if (ascender > input.y()) break;

			// Find order of magnitude difference needed to reach second component
			double difference = 0;
			while (ascender < input.y()) {
				ascender *= (double)10.0;
				difference += (double)1.0;
			}
			input.y() = input.y() / pow(10, difference);
		} while (0);

		// Readjust the sign of the result if. Earlier, it may have been changed to 
		// facilitate expedient adjustment.

		Eigen::Vector2d ret;
		if (readjust < 0) {
			ret = Eigen::Vector2d(-input.x(), -input.y());

		} else {
			ret = Eigen::Vector2d(input.x(), input.y());
		}

		return ret;
	}

	// Generic unit brevity abbreviation for derived units equal
	// to 10^-3 of the base
	// 
	// E.g., if the input is millimeters, its translation as meters
	// will be returned. Taking the inverse fulfills the counterposed
	// case.
	// ---------------------------------------------------------------------------
	double milli(double input)
	{
		return (input * pow(10, -3));
	}

	double normalize_gradient_component(double input)
	{
		if (0 < input < 1) return input;
		double ascender = 1;
		
		for (unsigned i = 0; i < 100; i++) {
			if (input > ascender && input < ascender * 10) break;
		}

		printf("Normalizing %f to %f\n", input, ascender * 10);
		return ascender * 10;
	}

	/*
	 * Adjust the components of a gradient vector such that both lie within the 
	 * interval 0 < delta < 1. This is accomplished by division according to the
	 * magnitude of the input. For example, if the partial derivative 
	 * delta S / delta x is 100 -- S represents the scalar valued cost function
	 * by which the gradient is defined -- then dx is divided by 100 to yield 1.
	 * 
	 * Division table is as follows.
	 * 
	 * 0 > x > 1        ---     /1
	 * 1 > x > 10       ---     /10
	 * 10 > x > 100     ---     /100
	 * 100 > x > 1000   ---     /1000
	 * 
	 * and so on
	 * -------------------------------------------------------------------------*/
	Eigen::Vector2d normalize_gradient(Eigen::Vector2d input)
	{
		return Eigen::Vector2d(normalize_gradient_component(input.x()), 
							   normalize_gradient_component(input.y())
							  );
	}


	static constexpr double R_universal = 8314.41;					// Universal gas constant
	static constexpr double gamma = 1.2;							// Heat capacity ratio Cp / Cv
	static constexpr double M = (double)12.0;					    // Molar mass of fuel-rich exhaust
	static constexpr double P_c = (double)20.0 * (double)1000000.0; // Chamber, Megapascals; 10^6
	//static constexpr double P_e = 101 * 1000;		                // Exhaust, Kilopascals; 10^3
	static constexpr double T_c = 3500.0;				            // Chamber temperature, K
	//static constexpr double m_dot = 150.0;			            // Mass flow rate, kg/s
	static constexpr double m_dot = 150.0;			                // Mass flow rate, kg/s

	double Area(double P)
	{
		const double term_1 = ((double)2.0 * gamma) / (gamma - (double)1.0);
		const double term_3 = M / (R_universal * T_c);
		const double term_2 = pow( (P / P_c), ( (double)2.0 / gamma) );
		const double term_4 = (double)1.0 - pow( (P / P_c), ( (gamma - (double)1.0) / gamma ) );

		const double radical = sqrt(term_1 * term_2 * term_3 * term_4);
		double result = m_dot / (P_c * radical);

		return result;
	}

	double v_e()
	{
		static constexpr double P_e = 101 * 1000;		                // Exhaust, Kilopascals; 10^3
		
		const double term_1 = (2.0f * gamma) / (gamma - 1.0f);
		const double term_2 = R_universal / M;
		const double term_3 = T_c;
		const double term_4 = pow(1.0f - (P_e / P_c), (gamma - 1.0f) / gamma);

		return sqrt(term_1 * term_2 * term_3 * term_4);
	}

	double A_t()
	{
		double term_1 = (      ( (double)2.0  )
			            / // --------------------------
			                  ( gamma + (double)1.0 )
			            );
		term_1 = pow(term_1, (     (gamma + (double)1.0)
			                 / // ------------------------
			                       (gamma - (double)1.0)
			                 ) 
		            );
		term_1 *= gamma;

		const double term_2 = M / (R_universal * T_c);

		const double radical = sqrt(term_1 * term_2);
		const double result = m_dot / (P_c * radical);

		return result;
	}

	void calculate_tapoff_area()
	{
		static constexpr double p_turbine = 1000000.0;
		printf("Turbine tapoff area: %f\n", Area(p_turbine));
	}

	void calc_power()
	{
		static constexpr double u   = 2600;                  //m/s
		static constexpr double rho = 0.249317;
		static constexpr double r   = 0.10;
		static constexpr double omega = 1251;
		static constexpr double h = 0.063;
		static constexpr double C_l = 1.0;

		const double v_blade = omega * r;
		printf("Blade velocity: %f\n", v_blade);

		const double v_relative = u - v_blade;

		const double A = h * r;
		printf("Blade area: %f\n", A);

		double L = 0.5 * rho * (v_relative * v_relative) * A * C_l;
		printf("Lift on blade: %f\n", L);

		double power = L * v_blade * 0.5;
		printf("Power: %f kW\n", (power*7)/1000);
	}

	void compute_channel_wall_stress()
	{
		static constexpr double F_c = 1767145.867;         // Total force on chamber interior area
		static constexpr unsigned N = 20;			   // Number of H2 channel + wall units
		static constexpr double F_p = F_c / (double)N; // Force per channel unit
		static constexpr double r_c = 0.025;		   // Radius of the combustion chamber
		static constexpr double L_c = 0.7539;		   // Length of the combustion chamber
		printf("Force per channel unit: %f\n", F_p);
		
		double t_post = 0.011;

		double C_c = (r_c * 2) * M_PI; // Chamber circumference
		printf("Circumference of combustion chamber was computed as %f m\n", C_c);

		double W_c = C_c / N; // Total width of each channel
		printf("The total width of a single channel was computed as %f m\n", W_c);

		double W_hydrogen = W_c - t_post;
		printf("Width of a single hydrogen channel was computed as %f m\n", W_hydrogen);

		double post_area = t_post * L_c; 
		printf("Total post area computed as %f m^2\n", post_area);

		double post_stress = F_p / post_area;
		post_stress = post_stress / (pow(10, 6));
		printf("Stress on a single post was computed as %f MPa\n", post_stress);

	}


	double m_to_inches(double x) { return x / 0.0254; }


	void print_area()
	{
		static constexpr double P_c_start = (double)20.01 * 1000000;		  // Chamber, Megapascals; 10^5
		static constexpr double P_e = 30 * 1000;		                     // Exhaust, Kilopascals; 10^3

		avtrax::avtrax_chart area_chart("Exit Area", cv::Scalar(0, 0, 0, 255));

	
		for (double i = P_c-1000; i > P_e; i -= 1000) {
			
			area_chart.plot_line_point(i / 50000.0, Area(i) * 150.0, cv::Scalar(0, 0, 255));
			

			printf("Area: %f\n", Area(i));

		}
		cv::waitKey(0);

		printf("Throat area: %f\n", A_t());
		printf("Exhaust velocity: %f\n", v_e());

		cv::waitKey(0);
	}

	double compute_N(double P, double r_i, double sigma, double r_s, double h_s)
	{
		const double term_1 = P * (r_i * r_i);
		const double term_2 = (double)2.0 * sigma * r_s * h_s;
		return term_1 / term_2;
	}

	double compute_r_o(double P, double r_i, double sigma, double tau, double N, double r_s)
	{
		const double term_1 = (P * (r_i * r_i) + tau * r_i) / sigma;
		const double term_2 = N * (r_s * r_s);

		return sqrt(term_1 + (r_i * r_i) + term_2);
	}

	double compute_sigma_tensile(double E, double epsilon)
	{
		return E / epsilon;
	}

	// Patricia Augustin
	// praugust@iastate.edu

	void compute_flange_parameters(double r_i,
		double P,
		double E,
		double tau,
		double r_s,
		double h_s
	)
	{
		static constexpr double yield_linear = 0.0005;
		double sigma = E * yield_linear;

		int N = (int)compute_N(P, r_i, sigma, r_s, h_s);
		double r_o = compute_r_o(P, r_i, sigma, tau, (double)N, r_s);

		printf("                    Computed Flange Parameters                     \n");
		printf("-------------------------------------------------------------------\n");

		printf("Outer radius: %f\nInner Radius: %f\n", r_o, r_i);
		printf("N: %i\nPressure within pipe: %f\n", N, P);

		printf("-------------------------------------------------------------------\n");
		printf("Results were computed according to the following parameter specifications: \n");
		printf("Elastic modulus: %f\n", E);
		printf("Torque acting on flange: %f\n", tau);
		printf("Derived value of sigma: %f\n", sigma);
		printf("Screw Height: %f\nScrew Radius: %f\n", h_s, r_s);

		double radial_difference = (r_o - r_i) * ((double)1.0 / 0.0254);
		printf("Interradial difference: %f\n", radial_difference);

		printf("\n\n\n");
	}

	void calculate_flange_list()
	{
		std::vector<double> screw_radial_sizes;
		screw_radial_sizes.push_back(0.00205);    // 8-32
		screw_radial_sizes.push_back(0.003125);   // 1/4"-20
		screw_radial_sizes.push_back(0.00390625); // 5/18"
		
		screw_radial_sizes.push_back(0.00742187); // 9/16"

		screw_radial_sizes.push_back(0.00714375); // 3/8"-16
		screw_radial_sizes.push_back(0.0125); // 1/2

		const double E_Ti_6Al_4V = (double)197.7 * pow(10, 9);
		const double P = (double)30.0 * pow(10, 6);
		static constexpr double r_i = (1.50F * 0.0254F);
		static constexpr double screw_height = 0.0125;
		static constexpr double tau = 0;

		for (double r_s : screw_radial_sizes) {
			printf("For screw radius %f: \n", r_s);

			compute_flange_parameters(r_i, P, E_Ti_6Al_4V, tau, r_s, screw_height);
		}
	}
	
















	static constexpr double omega = 1290;							  // Angular velocity of pump assembly,                 rad/s
				     double r_i = 0.0125;						      // Inner radius of pump, 			                    m
	static constexpr double r_o = 0.0762;							  // Outer radius of pump,                              m
	static           double V_blade = (-0.5 * (r_o + r_i)) * omega;   // Velocity of the blade point halfway between radii, m
	static constexpr double B = 0.0254;                               // Blade end-to-end distance,                         m
	static constexpr double N = 9;                                    // Number of blades for this row,                     Positive natural
	static constexpr double rho = 1140.0;							  // Density of liquid oxygen,                          kg/m^3
	static constexpr double inflow_circumferential = 0;
	static constexpr double m_dot_LO2 = 91;                           // Mass flow rate of oxygen into pump, kg/s
	static constexpr double lambda = 1.0;                             // Flow division constant
	
	double compute_L_x(double V_b,
		double alpha_b,
		double alpha_I
	)
	{
		const double term_1 = 0.5f * rho * (V_b * V_b) * (r_o - r_i) * B * sin(alpha_b - alpha_I);
		return term_1;
	}

	double compute_I_x()
	{
		// Axial velocity of inflowing oxygen according to total m_dot
		const double I_x = m_dot_LO2
			/ // ---------------------------------------------
			(rho * M_PI * (r_o * r_o - r_i * r_i))
			;

		printf("Computed axial velocity at pump entrance: %f m/s\n", I_x);
		return I_x;
	}

	double compute_r_i(double I_x, double h)
	{
		// Inner radius of blade row according to radial dimension -- i.e., height -- of a single blade
		const double r_i = (               m_dot_LO2 
						   /  //------------------------------
						      (   I_x * rho * M_PI * h * 2   )
						   ) 
						   - h/2;

		printf("Inner radius of the blade row as computed is %f m\n", r_i);
		return r_i; 
	}

	void inlet_flange_calculations()
	{
		printf("----------------------------------------------------------------------\n\n");
		static constexpr double o = 0.0127;			// Diametral dimension of the o_rings, 12.7 mm -- i.e., 1/2 of an inch -- expressed here in meters
		static constexpr double k = 3;              // Dimensionless constant of proportionality commanding the engulfment of the O-ring by the sealing region, positive natural
		static constexpr double w = o * k;          // Interradial span of the flange, meters
		printf("w -- i.e., the interradial distance -- was computed as %f\n", w);
		static constexpr double r_i = 0.082042;     // Radius of the interior surface of the LO2 supply pipe, meters

		static constexpr double x = 5;             // Acceleration experienced by the pipe as a multiple of the standard gravity, nonzero real
		static constexpr double rho_6061 = 2700;   // Density of 6061 aluminium alloy, kg/m^3
		static constexpr double H_pipe = 1.4;      // Dimension quantifying the axial extrusion of the pipe, meters

		// ----------------------------------------------------------------------------------------------------
		// The design of the sealing structure necessitates the confinement of deformations within the 
		// flange to a span suffienctly subordinate to the diametral size of the O-rings. See the essay
		// for details of the calculation of this deformation.

		 // Overabundance of the design's capacity beyond the calculated minimum, positive real
		static constexpr double factor_of_safety = 1.25;              

		static constexpr double epsilon = o / (4 * factor_of_safety);  // Constraining positive limit of elastic deformation
		static constexpr double Delta_x = o / (4 * factor_of_safety);  // Permissible boundary of shear strain
		printf("Epsilon calculated as %f\nDelta_X calculated as %f\n", epsilon, Delta_x);

		static const double E = (double)68.0F * pow(10, 9);            // Elastic modulus of 6061 aluminium alloy, GPa
		static const double G = (double)26.0F * pow(10, 9);            // Shear modulus of 6061 aluminium alloy, GPa

		// Thickness -- i.e., interrradial dimension -- of the LO2 supply pipe, 
		// attained by the cylinder stress equation, meters by the system facilitating its derivation
		static const double t = (              ((double)500.0F * pow(10, 3)) * r_i             )
			                    / // --------------------------------------------------------
			                    (                          G * epsilon                         ) * 5.0 // I need not justify 
			                    ;

		static const double r_o = r_i + t;         // Radius of the outer surface of the LO2 supply pipe
		printf("r_o computed as %f m -- according to a thickness of %f m -- equivalent to a value in inches of %f \n", r_o, t, m_to_inches(r_o));


		printf("Pipe thickness computed as %f\n", t);

		// Forced produced by the pipe when subjected to acceleration
		static const double F = M_PI * 2 * ((r_o + r_i) / 2) * H_pipe * rho_6061 * 9.81 * x * 0.5;
		printf("The force produced by the pipe when undergoing acceleration was calculated as %f\n", F);

		// Axial offset of the LO2 pipe from the flange -- i.e., the diameter of the curved flow reversal segment
		static constexpr double D = 0.452; // meters, correspoionding to 18 inches 

		static constexpr double r_s = 0.00635;   // Screw radius, 1/2 inches in diameter
		
		
	    // expressed in meters

		// Screw height as necessitated by elastic defomation
		const double h_s_elastic = sqrt(  (            2 * F * D               )
		                               /  // -----------------------------------
			                              (      2 * M_PI * r_s * E * epsilon     )
							           );
		printf("The screw height according to elastic considerations was computed as %f\n", h_s_elastic);
		
		// Screw height as determined by shear deformation
		const double h_s_shear = sqrt (   (           F * 2 * D * w         )
			                              / // -----------------------------
			                              (      G * 2 * r_s * Delta_x      )
									  );
		printf("The screw height according to shear forces was determined as %f\n\n", h_s_shear);
		printf("----------------------------------------------------------------------\n");
		printf("These values were produced for the following parameters. \n");
		
	}

	void calculate_v_e_x(double V_I_x, double alpha_b)
	{
		V_I_x = compute_I_x();

		// Blade velocity
		printf("Blade velocity at interradial midpoint specified as %f\n", V_blade);

		// Blade-relative flow velocity
		V_blade += inflow_circumferential;

		printf("Axial velocity specified at %f m/s and blade alpha specified as %f rad.\n", V_I_x, alpha_b);
		//const double V_b = (V_I_x + (-V_blade));
		const double V_b = sqrt((V_I_x * V_I_x) + (V_blade * V_blade));

		printf("V_b computed as %f m/s\n", V_b);
		// ------------------------------------------------------------------------


		// Incidence angle of flow
		const double alpha_I = M_PI / 2 - atan((-V_blade) / V_I_x);

		printf("Computed alpha_I: %f radians\n", alpha_I);
		// ------------------------------------------------------------------------


		// Distance between blades
		const double d = (((double)1.0f
			/  // --------------
			tan(alpha_I)
			)
			* sin(alpha_b) * B) - (cos(alpha_b) * B);
		printf("Distance between blades computed as %f m \n", d);
		// ------------------------------------------------------------------------

		// Circumferential distance of the blade at the midpoint
		const double x_B = cos(alpha_b) * B;
		printf("Circumferential distance of blade (x_B) computed as %f m\n", x_B);

		// Axial distance at the midpoint
		const double y_B = sin(alpha_b) * B;
		printf("The axial distance of the blade at the midpoint was computed as %f m\n", y_B);

		// Circumferential distance of blade at blade tip
		const double x_B_tip = (r_o / ((r_o + r_i) * 0.5)) * x_B;
		printf("Circumferential distance at blade tip: %f\n", x_B_tip);

		// Circumferential distance of the blade at the root
		const double x_B_root = (r_i / ((r_o + r_i) * 0.5)) * x_B;
		printf("Circumferential distance at blade root: %f\n", x_B_root);


		// Volume enclosed by a pair of blades
		const double Volume = M_PI * (r_o - r_i) * (1.0f / N) * B;
		printf("Volume between a pair of blades computed as %f m^3\n", Volume);
		printf("Mass enclosed by a single pair of blades: % f\n", rho * Volume);
		// ------------------------------------------------------------------------

		// Total lift
		printf("Total lift: %f N\n", compute_L_x(V_b, alpha_b, alpha_I));


		// Blade lift components
		const double L_x = sin(alpha_b) * compute_L_x(V_b, alpha_b, alpha_I);
		printf("Tangential lift component computed as %f N\n", L_x);
		const double L_y = cos(alpha_b) * compute_L_x(V_b, alpha_b, alpha_I);
		printf("Axial lift component computed as %f N\n", L_y);
		// ------------------------------------------------------------------------


		// Exit velocity components
		const double v_e_x = sqrtf((2 * L_x * B)
			/ //  -----------------------------------------------
			(rho * Volume * lambda)
		);

		printf("Tangential exit velocity computed as % f m / s\n", v_e_x);

		const double v_e_y = sqrtf((2 * L_y * B)
			/ //  ----------------------------------
			(rho * Volume * lambda)
		);

		printf("Axial exit velocity computed as %f m / s\n", v_e_y);

		// Number of blades
		const double N_blades = ((r_o + r_i) * M_PI) / d;
		printf("Number of blades: %f\n", N_blades);

		// Contacting angle of exit velocity triangle
		const double gamma_E = atan(v_e_x / (v_e_y - V_blade));
		printf("gamma_E: %f rad.\n", gamma_E);

		// Pitch of stator blades
		const double alpha_i = (M_PI / 2) - gamma_E;
		printf("Stator blade pitch -- i.e., alpha_i: %f rad\n", alpha_i);

		// Lifting area of a single stator blade
		const double A = sin(alpha_i - gamma_E) * B * (r_o - r_i);
		printf("Lifting area of a single stator blade: %f m^2\n", A);

		// Lift of a stator blade
		const double L_s = (v_e_x * v_e_x + v_e_y * v_e_y) * 0.5 * rho * A * 1.0;
		printf("Lift generated by a single stator blade: %f N\n", L_s);

		// Tangential lift component
		const double L_xs = cos(gamma_E) * L_s;
		printf("Tangential lift component: %f N\n", L_xs);

		// Chord length of a single stator blade
		const double B_stator = 2 * B;

		// Tangential velocity change experienced by the fluid during its passage through the stator row
		const double v_stator_exit_x = sqrt((L_xs * B_stator * 2)
			/ // ------------------------------------
			(rho * Volume)
		);
		printf("Tangential velocity change of fluid during cross-stator flow: %f m / s\n", v_stator_exit_x);
		// ------------------------------------------------------------------------

	}
	









	
	//
	// Heat exchanger
	// ------------------------------------------------------------------------------------------------------

	void heat_exhanger_calculations()
	{
		const double T_2 = 500;             // Temperature of the combustion chamber
		const double T_1 = 15;              // Temperature of LH2 within the flow channels
		      double delta_T = T_2 - T_1;   // Temperature difference
		const double r_o = 0.40;            // Radius of the outer wall of the combustion chamber
		const double k = 40.0;              // W/(m*K), thermal conductivity of Cu-Ni 90
		const double rho = 70.85;           // Density of liquid hydrogen, kg/m^3
		const double lambda = 0.09;        // Step size for integration 
		const double N_c = 133;              // Number of reinforcing elements -- i.e., cooling channels -- around combustion chamber
		const double C = 0.208;             // Coefficient representing the thickness of the reinforcing segment
		const double vertical = 0.0127;      // Vertical dimension of a given LH2 channel
		const double C_p = 15.0;            // J/K, Cp -- i.e., heat capacity -- of LH2
		const double K_0 = 15;              // K, temperature of the inflowing liquid hydrogen
		const double L = 1.6;               // meters, length of the heat exchanger
		const double m_dot = 20;            // kg / s, mass flow rate of liquid hydrogen

		const double m_dot_effective = m_dot / N_c;

		// Width of a single cooling channel
		//const double h = (((double)2.0 * M_PI * r_o) / N_c) * ((double)1.0 - C);
		const double h = (0.00635);
		printf("Calculated width of a single cooling channel: %f meters\n", h);

		// Heat transfer area for a single slice of lambda
		const double A_transfer = h * lambda;
		printf("Heat transfer area considered within a single iteration: %f\n", A_transfer);

		// Cross sectional area of flow channel
		const double A_flow = h * vertical;
		printf("Cross-sectional area of the flow channel: %f\n", A_flow);

		// Velocity of flow through a single cooling channel
		const double v_channel_flow = m_dot_effective / (rho * A_flow);
		printf("Velocity of flow through the channel: %f\n", v_channel_flow);

		// Dynamic pressure
		const double q = (0.5) * rho * pow(v_channel_flow, 2);
		printf("Dynamic pressure of fluid within the channel: %f\n", q);

		

		// Mass within a single slice of lambda, kilograms
		const double m_lambda = ((2 * M_PI * r_o) / N_c) * ((double)1.0 - C) * vertical * lambda * rho;
		printf("mass contained within a single slice of lambda: %f kg\n", m_lambda);

		double temperature = K_0; 
		double position = 0;
		while (position < L) {
			printf("Temperature: %f     |     Position: %f    |", temperature, position);
			double delta_K = (k) * delta_T * pow(lambda, 2) * ((h * rho * A_flow) / m_dot_effective);

			printf("    Change: %f, \n", delta_K);

			temperature += delta_K;
			position += lambda;

			delta_T = T_2 - temperature;
		}
	}

	void nozzle_wall_calculations()
	{
		const double T_2 = 500;             // Temperature of the combustion chamber
		const double T_1 = 15;              // Temperature of LH2 within the flow channels
		double delta_T = T_2 - T_1;         // Temperature difference
		const double r_o = 0.40;            // Radius of the outer wall of the combustion chamber
		const double k = 150.2;              // W/(m*K), thermal conductivity of 6061 aluminium alloy
		const double rho = 70.85;           // Density of liquid hydrogen, kg/m^3
		const double lambda = 0.005;        // Step size for integration 
		const double N_c = 130;              // Number of reinforcing elements -- i.e., cooling channels -- around combustion chamber
		const double C_p = 13.0;            // J/K, Cp -- i.e., heat capacity -- of LH2
		const double K_0 = 15;              // K, temperature of the inflowing liquid hydrogen
		const double L = 1.6;               // meters, length of the heat exchanger
		const double m_dot = 30;            // kg / s, mass flow rate of liquid hydrogen

		const double m_dot_effective = m_dot / N_c;

		// Width of a single cooling channel
		const double a = 0.00635;     // Minor axis of the ellipse defining the cooling pipelet geometry
		const double b = 0.0127;      // Major axis of an LH2 flow channel

		// Heat transfer area for a single slice of lambda
		const double A_transfer = a * lambda;
		printf("Heat transfer area considered within a single iteration: %f\n", A_transfer);

		// Cross sectional area of flow channel
		const double A_flow = M_PI * a * b;
		printf("Cross-sectional area of the flow channel: %f\n", A_flow);

		// Velocity of flow through a single cooling channel
		const double v_channel_flow = m_dot_effective / (rho * A_flow);
		printf("Velocity of flow through the channel: %f m/s\n", v_channel_flow);

		// Dynamic pressure
		const double q = (0.5) * rho * pow(v_channel_flow, 2);
		printf("Dynamic pressure of fluid within the channel: %f\n", q);

		// Mass within a single slice of lambda, kilograms
		const double m_lambda = A_flow * lambda * rho;
		printf("mass contained within a single slice of lambda: %f kg\n", m_lambda);

		// Time dwelt within the purview of a slice
		const double dwell_time = ((rho * M_PI * a * b) / m_dot_effective) * lambda;
		printf("Dwell time: %f\n", dwell_time);

		// Number of slices of lambda along the flow path
		uint32_t slices = L / lambda;
		printf("Slices: %i\n", slices);

		std::vector<double> fluid_flow_temperatures;
		std::vector<double> nozzle_wall_temperatures;
		for (uint16_t i = 0; i < slices; i++) {
			nozzle_wall_temperatures.push_back(300);
			fluid_flow_temperatures.push_back(20);
		}

		
		const double CpH2 = 1 / (C_p * m_lambda);
	

	TEMPERATURE_RESTART:
		double temperature = K_0;

		double position = 0;

		while (position < L) {

			const uint16_t slice = position / lambda;

			printf("Temperature: %f     |     Position: %f    |", temperature, position);
			double delta_K = CpH2 * (k)*delta_T * pow(lambda, 2) * pow(a, 2) * ((rho * M_PI * b) / m_dot_effective);

			printf("    Change: %f, \n", delta_K);

			temperature += delta_K;
			position += lambda;

			fluid_flow_temperatures[slice] = temperature;

			delta_T = T_2 - temperature;
		}

		position = 0;
		while (position < L) {

			static constexpr double timestep = 0.000253;

			const uint16_t slice = position / lambda;
			const double Cp6061 = 1 / (897 * a * lambda * 0.001);

			printf("Slice: %i\n", slice);

			const double exhaust_difference = 500 - nozzle_wall_temperatures[slice];
			const double flow_difference = nozzle_wall_temperatures[slice] - 20;

			const double exhaust_K = Cp6061 * (k) * exhaust_difference * lambda * a * timestep;
			printf("Temperature inflow to nozzle walls for given timestep: %f\n", exhaust_K);

			const double LH2_K = Cp6061 * (-k) * flow_difference * pow(lambda, 2) * pow(a, 2) * ((rho * M_PI * b) / m_dot_effective);
			printf("Temperature outflow from nozzle walls for a given timestep: %f\n", LH2_K);

			const double change = exhaust_K + LH2_K;
			nozzle_wall_temperatures[slice] += change;

			printf("temperature: %f\n", nozzle_wall_temperatures[slice]);

			position += lambda;
		}
		goto TEMPERATURE_RESTART;
	}



	// ------------------------------------------------------------------------------------------------------
	//
	// Centrifugal Pump Impeller Geometry 
	// ------------------------------------------------------------------------------------------------------
	//
	// 
	//     This utility facilitates the design of a centrifugal
	//     pump impeller via specifying the blades as it evolves
	//	   towards the rotor edge. The coriolis force is used 
	//     to attain an initial direction of displacement for
	//	   outflowing fluid, and using this flow angle, a blade 
	//	   geometry that will ideally use the reactive force of 
	//     lift to further accelerate the flow
	//     
	// -------------------------------------------------------- */

	// -----------------------------------------------------------------------------           
	// 	                                                                                       
	//  This is labyrinthine in terms of the multiple
	//  access points for these. The general pattern is:                                         
	// 
	//  1. They hold their initialization values -- i.e, 0 --  before the offset 
	//     computation progression begins. 
	// 
	// 	2. The initial values for these variables are specified in the 
	// 	   Offset Series function; it copies them to the global variables
	// 	   before entering the iterative portion
	// 
	// 	2. The Offset Series function calls the function for computing singular
	// 	   offsets; the global variables are used as arguments
	// 
	//	3. The Singular Offset Function calls the numerical method for traversal time,
	// 	   the previous starting conditions are likewise passed
	// 
	// 	4. The integrator calculates the values achieved by these variables when 
	//     r = r_0 +S, and the global variables are updated with the new values.
	// 
	// 	5. The previous chain of functions returns to the Offset Series loop
	// 
	// 	7. The next iteration closes the cycle by again passing the global values
	//		
	// 
	// 
	//                   * <-------------------- *
	// 	                 |                       |
	//                   |      Series Loop      |  
	//                   ↓                       |
	// 	                 * --------------------> *
	//                                      |
	//                                      | 
	//          -----------------           ↓
	//		   | Passage Time &  |__     (passed)            
	//		   | Offset          |  | <------------
	// 	        -----------------   |              |
    // 	         |__________________|              |
	//			                                   |
	//              |                              |
	//              ↓                              |
	//    * <------------                          |
	//    |              |                         |
	//    |   Iterator   |                         |
	//    |    (Loop)    |                         |
	//    ↓              |                         |
	// 	   ------------> *                         |
	//      |   |   |                              |
	//      1   ... n   -- Repeated calls as       |
	//      ↓   ↓   ↓      flow passage across     |
	//      --------       [r_0, r_1] is solved    |
	//     |   	    |                              |
	//     | Global | ---------------------------->*
	//     |        |         
	//      --------
	// 
	// 
	// 
	//      -----------------------------------------------------------------------
	//     |                                                                       |
	//     |                     Overarching Context:                              |
	//     |             Multiaxial Flow Deflection Algorithm                      |               
	//     |         
	//      
	// 
	//                     ----------> 
	//                    |    Iterative c
	// ------------ -----------------------------------------------------------------

	double flow_radial_velocity = 0;       // m/s
	double flow_radial_position = 0;       // m
	double overarching_time = 0;           // s 
    double S = milli(1);             // Offset, m, converted from millimeters

	// Classical Runge-Kutta Step Function for the blade angle calculations hereafter
	// These values are localized at the beginning of the iteration round; the subscript "_n" denotes this
	double f_theta ( double time,             // Time
		             double velocity,         // Radial velocity
		             double r                 // Radial position
	               ){

		return omega * omega * r;
	}

	void iterate_flow_properties ( double h,     
									 double velocity,
									 double r,
										double time
	                             ){

		const double k_1 = f_theta(time            ,  velocity                  ,  r                                            );
		const double k_2 = f_theta(time + (h / 2)  ,  velocity + (h / 2) * k_1  ,  r + velocity * (h / 2) + (0.5) * k_1 * h * h );
		const double k_3 = f_theta(time + (h / 2)  ,  velocity + (h / 2) * k_2  ,  r + velocity * (h / 2) + (0.5) * k_2 * h * h );
		const double k_4 = f_theta(time +  h       ,  velocity +  h      * k_3  ,  r + velocity *  h      + (0.5) * k_3 * h * h );

		// RK slope average -- Cf. AVTRAX integrator fundametal utility segment
		double k = ((double)1 / (double)6) * (k_1 + 2 * k_2 + 2 * k_3 + k_4);

		// Radial position update
		r += ( h * velocity + ((double)0.5)*k*h*h );
		flow_radial_position = r;

			   ///\\\/// Diagnostic: position increment 
			   const double position_increment = (h * velocity + ((double)0.5) * k * h * h);
			   const double proportion_to_S = S / position_increment;
			   printf("radial increment:%f\n", position_increment);

		// Radial velocity update
		velocity = velocity + h * k;
		flow_radial_velocity = velocity;

		// Time update 
		time += h;

		overarching_time = time;
	}

	// Numerically compute the time taken for a flow parcel to traverse S
	//----------------------------------------------------------------------------
	double compute_passage_time(double r_0,        // m, Initial radial position &
		                        double v_radial_0  // m/s, radial velocity
	                           )
	{

		// Time step, one order of magnitude reduced
		// from the time taken by the radial velocity to traverse S
		const double h = S / (   ( (double)10.0F ) * flow_radial_velocity );

		// Import arguments to overarching value repositories
		const double r_1 = r_0 + S;

		flow_radial_velocity = v_radial_0;
		flow_radial_position = r_0;
		
		// This may hold a nonzero value from a frevious enactment of this segment; 
		// its erasure ensures that the algorithm will function properly when 
		// plurally called

		unsigned elapsed_iterations = 0; 
		while (flow_radial_position < r_1) {
			iterate_flow_properties(h, 
				                    flow_radial_velocity,
									flow_radial_position,
									overarching_time
									);


			printf("Iteration round %i, radial velocity: %f, radial position %f\n", 
				   elapsed_iterations, flow_radial_velocity, flow_radial_position
				   );
			
			elapsed_iterations++;
		}
	
		printf("Total time for traversal calculated as %f s\n", overarching_time);
		return overarching_time;
	}

	

	// End region of global variable sharing by plural functions
	// -----------------------------------------------------------------------------------------------------
	///////////////////////////////////////////////////////////////////////////////////////////////////////
	



	// Begin offset series portion
	// -----------------------------------------------------------------------------------------------------
	////////////////////////////////////////////////////////////////////////////////////////////////////////
	
	//Angular offset of the flow from Coriolis force during passage through S
	double compute_coriolis_flow_offset(double r_0, double v_0) {

		const double r_1 = r_0 + S;
		const double difference_of_squares = ((r_1 * r_1) - (r_0 * r_0));

		const double dividend_term = (double)2.0F;
		const double divisor_term = pow(omega, 3) * difference_of_squares * compute_passage_time(r_0, v_0);

		const double theta = atan(dividend_term / divisor_term);
		const double theta_prime = M_PI - (M_PI / 2) - theta; 

		printf("(coriolis_offset): theta' computed as %f\n", theta_prime);
		return theta_prime; 
	}

	//static constexpr double S = 0.005;
	//static constexpr double omega = 1920; // rad/s

	// Initial radial velocity
	double v_1_external = 1.0;

	double calculate_v_1(double r_0, double v_0_tangential)
	{
		const double term_1 = pow(omega, 2.0F) * ((double)0.5F) * ((double)2.0F * r_0 * S + pow(S, 2.0F));
		return sqrt(term_1) + v_0_tangential;
	}

	double calculate_t(double v_1, double v_0)
	{
		const double quotient = S / (v_1 + v_0);
		return ((double)2.0F * quotient);
	}

	double calculate_local_blade_direction(double r_0, double v_0_tangential)
	{
		// Outer radius at final moment of the traversal round
		const double r_1 = r_0 + S;
		//printf("Outer radius computed as %f\n", r_1);

		// Radial velocity at the conclusion of the traversal round
		const double v_1 = calculate_v_1(r_0, v_0_tangential);
		//printf("Radial velocity at terminus of traversal computed as %f\n", v_1);

		// This measures the time during which the traversal process proceeds to completion
		const double t = calculate_t(v_1, v_0_tangential);
		//printf("Time encompassing the traversal process computed as %f\n", t);


		// ----------------------------------------------------------------------------------------------------------------
		// 
		// This calculation is performed according to the following specification.
		// 
		//  
		//
		//               -1|       S         |              -1 |   1   | 
		//      lim   tan  | --------------- |   =  lim   tan  | ----- |
		//     S-->0       |   tω (r - r  )  |      t->0       |   tω  |
		//                 |        1   0    |
		//
		// 
		// 
		// The comprehensive derivation of this equality is present in the Engine Design Documentation.
		// Specifically, refer to pages 7-10. 
		// 
// 
		//
		// ----------------------------------------------------------------------------------------------------------------

		const double divisor_term = t * omega;
		const double internal_quotient = (double)1.0F / (divisor_term);
		//  printf("Internal quotient -- i.e., the value supplied to the inverse tangent function -- was computed as %f\n", internal_quotient);

		const double reflexive_angle = M_PI / 2 - atan(internal_quotient);
		printf("Offset calculated to be %f radians | %f degrees | Radial velocity: %f\n", reflexive_angle,
			(180 / M_PI) * reflexive_angle, v_1);

		v_1_external = v_1;

		return reflexive_angle;
	}


	void compute_offset_sequence(std::vector<Eigen::Vector3d>* flow_path_trace)
	{
		avtrax::visualizer* Visualizer = new avtrax::visualizer(30, 0.9, 0.9, "Impeller Flow Trajectory", 5000);
		avtrax::value_color_bar color_bar(&(Visualizer->bg_mat), cv::Rect(20, 20, 100, 100), 80, 0);
		color_bar.populate();

		
		// Unit: m, inner defining bound of the cross-sectional flow area at the start of passage. 
		static constexpr double r_start = 0.0254;
		flow_radial_position = r_start;

		//Unit: m/s, radial velocity of the inflowing fluid
		static constexpr double v_start = 2;
		flow_radial_velocity = v_start;

		// Unit: m, outer radius of rotor
		static constexpr double r_impeller = 0.075400;

		// Unit: m, maximum axial displacement acheived along the merdidional flow path
		static constexpr double l_impeller = 0.3454;
	

		Eigen::Vector3d S_v  (0,      // X-axis is along the impeller's rotation axis
			                  S,      // The initial velocity occurs exactly in a radial direction
			                  0       // transverse motion along planes to which the X- or rotation axis is normal
		                      );

		Visualizer->vector(Eigen::Vector3d(0, 0, 0), S_v, cv::Scalar(0, 255, 255, 255));

		// The individual offsets are applied by rotating the prior instance about this axis.
		Eigen::Vector3d X_v(1, 0, 0);
		//
		// Quaternion facilitates rotation hereabout
		Eigen::Quaterniond Q_a;

			Visualizer->vector(Eigen::Vector3d(0, 0, 0), X_v, cv::Scalar(0, 0, 255, 255));
			Visualizer->draw();
			cv::waitKey(0);


		// The "primary" flow path under consideration here emerges at a 
		// linearly exclusive position of
		//			 ]		//			p_f0 = [ 0,  r_impeller,  0 ]
		// 
		// Accordingly, the displacement path begins here
		//   
		// Total present sum of displacements
		Eigen::Vector3d Sigma_v (0, r_start, 0);

			Visualizer->point(Sigma_v, cv::Scalar(150, 20, 230));
			Visualizer->vector(Eigen::Vector3d(0, 0, 0), Sigma_v, cv::Scalar(0, 0, 255, 255));
			Visualizer->draw();
			cv::waitKey(0);

			// -----------------------------------------------------------------------------------------------
			//
			// Test: Draw a number (N) of radially extensive segments satisfying norm = r_impeller
			//       equidistantly rotated about X_v
			//
			//--//
			    //
				//	
				//////////////////////////////////////////////////////////////////////////////////////////////
				Eigen::Vector3d R_v_ (0, r_impeller, 0);
				Eigen::Quaterniond Q_Rv_; 


				//
				// The selection of this is arbitrary. In a production case, this is a prime whose LCD 
				// with the other blade counts is 1. This prevents the emergence of catastrophic resonance 
				// phenomena with the oscillatry input of the other blades and turbines. 
				// Further, the number of blades is determined by the angle of attack with which 
				// the inflowing fluid must contact the initial portions of the rotor -- i.e., the mostly
				// axial portion of the meridional flow path. 
				// ---------------------------------------------------------------------------------------
				static constexpr double N_blades_ = (double)   50.0F;
				const double R_theta_ = (M_PI * 2) / N_blades_;

				Q_Rv_.w() = cos(R_theta_ / 2);  Q_Rv_.vec() = X_v * sin(R_theta_ / 2);

				Eigen::Vector3d R_v_last_ = R_v_;

				///\\\///\\\///\\\///\\\///

				Eigen::Vector3d Sigma_v_prime_     = Sigma_v;
				Eigen::Vector3d Sigma_v_prime_last_ = Sigma_v;

				// Simultaneously, appropriate the contextually primordial value of the
				// displacement vector to draw the inner radius -- i.e., the point of flow entry

				for (unsigned i=0; i < ( (unsigned int) N_blades_); i++) {

					// Impeller outlet radius 
					// --------------------------------------------------------------------------------
					
					// Radial segment
					Visualizer->vector(Eigen::Vector3d(0, 0, 0), R_v_, cv::Scalar(255, 255, 0, 255));

					R_v_ = Q_Rv_ * R_v_; 
					
					// Line from tip of previous radial line to the subsequent member
					// of this progression -- i.e., the next line produced immediately 
					// prior via rotation of R_v_
					Visualizer->vector(R_v_last_, R_v_, cv::Scalar(255, 255, 0, 255));

					Visualizer->draw();
					cv::waitKey(0);

					R_v_last_ = R_v_;


					// Inner radius
					// -------------------------------------------------------------------------------

					Visualizer->vector(Eigen::Vector3d(0, 0, 0), Sigma_v_prime_, cv::Scalar(0, 255, 0, 255));

					Sigma_v_prime_ = Q_Rv_ * Sigma_v_prime_;

					Visualizer->vector(Sigma_v_prime_last_, Sigma_v_prime_, cv::Scalar(0, 255, 0, 255));

					Visualizer->draw();
					cv::waitKey(0);

					Sigma_v_prime_last_ = Sigma_v_prime_;

				}


		for (double r_xi = r_start; r_xi < r_impeller; r_xi += S) {

			//Visualizer->vector(Sigma_v, S_v * 100, color_bar.sample(flow_radial_velocity));

			Visualizer->vector(Sigma_v, Sigma_v + S_v, color_bar.sample(flow_radial_velocity));
			

			Visualizer->draw();
			cv::waitKey(0);


			//double loop_theta = calculate_local_blade_direction(r_xi, v_1_external);
			//printf("Loop theta computed as %f\n", loop_theta); 
			//printf("r_xi: %f\n", r_xi);
			//cv::waitKey(0);

			double loop_theta = M_PI/2 - compute_coriolis_flow_offset(flow_radial_position, flow_radial_velocity);
			printf("Second theta: %f\n", loop_theta);
			cv::waitKey(0);


			Q_a.w() = cos(loop_theta / 2); Q_a.vec() = X_v * sin(loop_theta / 2);
			Eigen::Vector3d O_v = Q_a * S_v;

		
			flow_path_trace->push_back(S_v);
			Sigma_v += S_v;

			printf("flow_radial_position: %f\n", flow_radial_position);

			r_xi = flow_radial_position;
			S_v = O_v;
		}


	}

	void progressive_geometry()
	{
		// ------------------------------------------------------------------------------------
		// Reference Frames
		// ------------------------------------------------------------------------------------

		// R, Impeller reference frame
		const Eigen::Vector3d X_R = Eigen::Vector3d(1, 0, 0);
		const Eigen::Vector3d Y_R = Eigen::Vector3d(0, 1, 0);
		const Eigen::Vector3d Z_R = Eigen::Vector3d(0, 0, 1);

		// P, Prism reference frame, changes during iteration
		Eigen::Vector3d X_P = Eigen::Vector3d(1, 0, 0);
		Eigen::Vector3d Y_P = Eigen::Vector3d(0, 1, 0);
		Eigen::Vector3d Z_P = Eigen::Vector3d(0, 0, 1);

		// ------------------------------------------------------------------------------------
		// Flow Conditions at Inlet
		// ------------------------------------------------------------------------------------

		// Velocity of inflowing fluid expressed in an impeller-centered impeller-fixed reference frame
		Eigen::Vector3d v_0_R = Eigen::Vector3d(20, 0, 0); 

		// Flow velocity at the primordial commencement of a single iteration. This is expressed
		// within the iteration-specific reference frame -- i.e., P, -- by which the geometric abstraction
		// encompassing the same is specified 
		Eigen::Vector3d v_0_P; 

		// ------------------------------------------------------------------------------------
		// Impeller Geometry
		// ------------------------------------------------------------------------------------

		// Inner radius -- i.e., norm of a vector from the X_R axis to D -- at the impeller entrance 
		const double r_0 = 0.0254;
		
		// Inner radius -- by the same definition as above -- at the locality where flow exits the impeller
		const double r_1 = 0.075400;

		// Interradial distance at the impeller entrance -- specifies H for initial iteration
		// Unit: m. Specifies r within each iteration; this takes r_0 as an initial value 

		double r_n =  sqrt (               m_dot_LO2 
			               / // ------------------------------
			                  (     rho * v_0_R.norm() * M_PI    )
			               );                                             -   pow(r_0, 2);

		
		


		
	}

















































	void curved_pipe_calculations()
	{
		const double r = 0.18;          // Radius of curvature, meters
		const double r_p = 0.046863;      // Radius of pipe, meters
		const double m_dot = 60.0;     // kg/s, mass flow through pipe
		const double rho = 70.85;      // Density of flowing LH2, kg/m^3
		const double lambda = 0.0005;   // Size of a single parcel, meters -- oriented along the flow axis

		// Velocity at station 0
		const double v_0 = m_dot / (rho * pow(r_p, 2) * M_PI);
		printf("Velocity at station 0 computed as %f\n", v_0);

		const double theta = 1.2;     // Anglular measurement subtending the arc from station 0 to station 1, radians

		// Anglular measurement from the x-axis to v_1, radians
		const double theta_1 = (M_PI / 2) - theta;
		printf("theta_1 computed as %f\n", theta_1);
		
		// Components of velocity vector at station 1, meters/second
		const double v_1_x = cos(theta_1) * v_0;
		const double v_1_y = sin(theta_1) * v_0;
		printf("v_1_x: %f m/s    |     v_1_y: %f m/s\n", v_1_x, v_1_y);

		// Offset from station 0 to station 1 -- i.e., p_1 - p_0
		const double Delta_x = r - cos(theta) * r;
		const double Delta_y = sin(theta) * r;
		printf("Delta x: %f meters    |    Delta y: %f meters\n", Delta_x, Delta_y);

		// Work values per parcel for the entire traverse through the pipe
		const double W_x = (0.5) * pow(r_p, 2) * M_PI * lambda * rho * pow(v_1_x, 2);
		const double W_y = (0.5) * pow(r_p, 2) * M_PI * lambda * rho * abs(pow(v_1_y, 2) - pow(v_0, 2));
		printf("W_x: %f        |        W_y: %f\n", W_x, W_y);

		// Discretized forced exerted on parcels during passage through the pipe
		const double F_x = W_x / Delta_x;
		const double F_y = W_y / Delta_y;
		printf("F_x: %f newtons       |       F_y: %f newtons\n", F_x, F_y);

		// Length of flow path, meters
		const double L = r * theta;
		printf("Length of flow path computed as %f meters\n", L);

		// Number of parcels instantaneously involved in passage through the pipe
		const double parcels = L / lambda;
		printf("Number of parcels contained within flow path computed as %f\n", parcels);

		// Total force exerted on wall of pipe
		const double F_total = parcels * (F_x + F_y);
		printf("Total force: %f newtons\n", F_total);

		const double A_half_pipe = M_PI * r_p * L;
		printf("Induced pressure: %f Pa", F_total / A_half_pipe);
	}
};

#endif