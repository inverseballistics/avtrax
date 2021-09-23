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

int main(){
	avtrax::calculate_flange_list();

	return 0;

	avtrax::integrator test;

	std::vector<avtrax::flight_report> reports;

	for (int sample = 0; sample < 10; sample++) {
		printf("Sample %i,\n", sample);

		double velocity_randomized = owj::normal_wrapper(40, 0.5);
		double theta_randomized = owj::normal_wrapper(-0.2, 0.25);

		avtrax::flight_report Report = test.simulate_for_parameters(Eigen::Vector3d(0, 10, 0), velocity_randomized, theta_randomized);
		reports.push_back(Report);
	}

	std::vector<std::pair<double, double>> data;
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

	return 0;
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
