// avtrax.cpp : This file contains the 'main' function. Program execution begins and ends there.
//

#include <iostream>
#include <opencv2/core.hpp>
#include <opencv2/highgui.hpp>

#include <Eigen/Core>

#include "Projectile/avtrax_chart.hpp"
#include "Projectile/AVTRAX_utilities.hpp"
#include "Projectile/integrator.hpp"
#include "Projectile/simple_quadratic_model.hpp"
#include "Projectile/simple_regression_model.hpp"
#include "Projectile/visualizer.hpp"


#include "Utilities/DBG.h"
#include "Utilities/digit_utilities.h"
#include "Utilities/mat_inspector.hpp"
#include "Utilities/problem_utilities.h"
#include "Utilities/random_source_wrapper.h"
#include "Utilities/round_to_interval.h"
#include "Utilities/sample_loader.hpp"

long double f(double x)
{
	double term_1 = 3.0F;
	double term_2 = sqrt(x);

	return term_1/term_2;
}

 int main()
 {
	
	 //avtrax::calculate_flange_list();

	// return 0;

	//std::vector<Eigen::Vector3d>* impeller_flow = new std::vector<Eigen::Vector3d>;
	//avtrax::compute_offset_sequence(impeller_flow);


	
	//return 0;*/

	// Latent variable vector
	avtrax::_LAMBDA_vector initial_LVs;
	initial_LVs.mass = 0.3;
	initial_LVs.C_L = 0.112;
	initial_LVs.C_D = 0.012;
	initial_LVs.rho = 1.2;

	




	/*std::vector<std::pair<double, double>> data;
	for (auto i : reports) {
		std::pair<double, double> n_data;
		n_data.first = i.downrange_at_apogee().x();
		n_data.second = i.altitude_at_apogee();
		
		data.push_back(n_data);
	}

	cv::waitKey(0);

	avtrax::simple_regression_model model(data);
	
	cv::waitKey(0);

	model.draw_chart();

	printf("done drawing chart\n");

	while (1) {
		model.draw_fitness_landscape();
		cv::waitKey(0);
	}

	cv::waitKey(0);

	return 0;*/
}

// Run program: Ctrl + F5 or Debug > Start Without Debugging menu
// Debug program: F5 or Debug > Start Debugging menu

// Tips for Getting Started: 
//   1. Use the Solution Explorer window to add/manage files
//   2. Use the Team Explorer window to connect to source control
//   3. Use the Output window to see build output and other messages
//   4. Use the Error List window to view errors
//   5. Go to Project > Add New Item to create new code files, or Project > Add Existing Item to add existing code files to the project
//   6. In the future, to open this project again, go to File > Open > Project and select the .sln file
