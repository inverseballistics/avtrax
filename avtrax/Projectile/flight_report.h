
#ifndef FLIGHT_REPORT_H
#define FLIGHT_REPORT_H

#include <map>
#include "variogram_fitter.hpp"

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

		// Initial velocity
		double initial_velocity = 0;

		// Standard deviation of wind from the mean
		double wind_variability = 0;

		// Precise mass of projectile -- this varies for real flights or variable simulations
		double mass = 0;

		// Vector representing the orientation of the launching device
		Eigen::Vector3d launch_direction = Eigen::Vector3d(0, 0, 0);   

		// Elevation of launching device
		double elevation = 0;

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
		
		double altitude_at_apogee() { return position_at_apogee.y(); };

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

			// Populate the apogee altitude variable -- which is populated from a vectorial value via a function call -- for the first 
			// request for this variable. The pricipal position of such a request is detected via an unpopulated value in the ident-void* map

			if (ident == "altitude_at_apogee" && variables_by_name[ident] == nullptr) {
				variables_by_name["altitude_at_apogee"] = new double ( altitude_at_apogee() );
			}

			variables_by_name["mass"]               = (void*)&(this->mass);
			variables_by_name["elevation"]          = (void*)&(this->elevation);
			variables_by_name["initial_velocity"]   = (void*)&(this->initial_velocity);

			return variables_by_name[ident];
		}
	};


	// --------------------------------------------------------------------------
	// Statistical functions -- i.e., calculation of variograms and covariance 
	// functions derived from the same
	// --------------------------------------------------------------------------
	

	class IV_values {
	public:
		std::vector<int64_t> values;
		std::string ident;
		avtrax::IV_values* next{ nullptr };
	};

	class flight_record_tracking {
	private:
		std::vector<avtrax::flight_report> real_flight_reports;
		std::vector<avtrax::flight_report> simulated_flight_reports;

	public:
		avtrax::IV_values access_variables(bool real_versus_simulated,
			/* True for actual, false for simulated*/

			std::string ident,
			/* Fixed identifier */

			std::function<bool(std::string, avtrax::flight_report)> report_exclusion
		)
		{

			avtrax::IV_values ret;

			if (real_versus_simulated) {

				for (avtrax::flight_report i : real_flight_reports) {
					if (!report_exclusion(ident, i)) {
						const int64_t iteration_value = *((int64_t*) i.get_variable_by_name(ident) );
						ret.values.push_back(iteration_value);
					}
				}
			}
			else {

				for (avtrax::flight_report i : simulated_flight_reports) {

					bool report_exclusion_probe = report_exclusion(ident, i);

					if ( !(report_exclusion(ident, i)) ) {
						const int64_t iteration_value = *( (int64_t*) i.get_variable_by_name(ident) );
						ret.values.push_back(iteration_value);
					}
				}
			}

			return ret;
		}

		avtrax::IV_values* build_variable_value_ring(bool real_versus_simulated,
										             std::vector<std::string> variable_identifiers,
												     std::map< std::string, std::function< bool(std::string, avtrax::flight_report) >> exclusion_map
		)
		{

			avtrax::IV_values* ret = nullptr;



			for (unsigned i = 0; i < variable_identifiers.size(); i++) {

				avtrax::IV_values* local_independent_variable_samples =
					new avtrax::IV_values( this->access_variables(real_versus_simulated,
																  variable_identifiers[i],
																  exclusion_map[variable_identifiers[i]]
										                         )
										 )
										 ;	

				if (i == 0) {
					ret = local_independent_variable_samples;

				}
				else {
					avtrax::IV_values* attachment_superordinate = ret;

					while (attachment_superordinate->next != nullptr) {
						attachment_superordinate = attachment_superordinate->next;
					}
					attachment_superordinate->next = local_independent_variable_samples;
				}

				// Ensure closure of the list for the last IV_values object appended
				// to the singly linked list during iteration
				if (i == variable_identifiers.size() - 1) {
					local_independent_variable_samples->next = ret;
				}
			}



			return ret;
		}

		void add_simulated_report(avtrax::flight_report novel_report) {
			simulated_flight_reports.push_back(novel_report);
		}

		static std::map< std::string, std::function< bool(std::string, avtrax::flight_report) >> 
			propagate_exclusion_map_function ( std::function< bool(std::string, avtrax::flight_report)> original_report_exclusion_function, 
				                               std::vector<std::string> variable_identifiers
			                                 )

		{
			std::map< std::string, std::function< bool(std::string, avtrax::flight_report) >> ret;
			for (std::string i : variable_identifiers) {
				ret[i] = original_report_exclusion_function;
			}

			return ret; 
		}

	};

	class simulation_metamodel {
	public:

		// The first IV_values object in the value ring encodes the dependent variable -- 
		// this accords with the univariate quality of the model
		avtrax::IV_values* value_ring;
		double stationary_variance;
		Eigen::MatrixXd precomputed_square_symmetrical_covariance_matrix;

		avtrax::SphericalFit fitted_model;

		simulation_metamodel(avtrax::IV_values* n_value_ring,
							 double n_stationary_variance
							):
							 value_ring(n_value_ring),
							 stationary_variance(n_stationary_variance)
		{
			// Ensure equality of the number of variable samples in each object
			const unsigned initial_variable_sample_count = n_value_ring->values.size();

			void* initial_object = n_value_ring;

			for (avtrax::IV_values* i_value = n_value_ring->next; i_value != initial_object; i_value = i_value->next) {

				printf("%p\n", i_value);

				if (i_value->values.size() != initial_variable_sample_count) {
					printf("inequivalence among the counts of variables from the current IV_values object (%p) to the first (%p)\n",
						i_value,
						initial_object
					);
				}
			}
		}

		void value_ring_diagnostics()
		{
			int i_periodicity = 0;
			for (avtrax::IV_values* i = value_ring; i_periodicity < 10; i = i->next)
			{
				printf("i address %p\n", (void*) &i);
	
				for (int j = 0; j < (i->values.size()); j++) {
					int64_t z_j_plain_value = i->values[j];
					double z_i_reinterpreted = *( (double*)&z_j_plain_value );

					printf("plain: %i | reinterpreted: %f \n", z_j_plain_value, z_i_reinterpreted);
				}

				i_periodicity++;
			}
		}

					
		bool fit_semivariogram_from_ring(int N_bins = 12,
									     int minPairsPerBin = 10,
										 bool force_plateau_at_H = true
									    )
		{
			const unsigned N = value_ring ? static_cast<unsigned>(value_ring->values.size()) : 0u;
			if (!value_ring || N < 3) {
				std::cerr << "[fit_variogram_from_ring] Not enough samples.\n";
				return false;
			}

			// 1) Max IV-space separation
			const double Hmax = H();
			if (!(Hmax > 0.0) || !std::isfinite(Hmax)) {
				std::cerr << "[fit_variogram_from_ring] Bad Hmax.\n";
				return false;
			}

			double sill = apogee_sample_variance_from_ring();
			if (!std::isfinite(sill) || sill <= 0.0) {
				sill = apogee_sample_variance_from_ring();
				stationary_variance = sill; // keep in sync
			}
			if (!std::isfinite(sill) || sill <= 0.0) {
				std::cerr << "[fit_variogram_from_ring] Bad sill.\n";
				return false;
			}

			std::vector<avtrax::VarioBin> bins;
			bins.reserve(static_cast<size_t>(N_bins));

			const double bin_w = Hmax / static_cast<double>(N_bins);
			const double halfw = 0.5 * bin_w;

			for (int k = 0; k < N_bins; ++k) {
				const double h_center = (k + 0.5) * bin_w;

				int nPairs = 0;
				for (unsigned i = 0; i < N; ++i) {
					for (unsigned j = i + 1; j < N; ++j) {
						const double hij = compute_Euclidean_distance(i, j);
						if (std::abs(hij - h_center) < halfw) ++nPairs;
					}
				}

				const double gamma_hat = empirical_semivariogram(h_center, halfw);
				bins.push_back(avtrax::VarioBin{ h_center, gamma_hat, nPairs });
			}

			// 4) Fit spherical with fixed sill
			try {
				fitted_model = avtrax::fit_spherical_variogram(
					bins,               // empirical points
					sill,               // fixed sill
					Hmax,               // max lag
					force_plateau_at_H, 
					minPairsPerBin      
				);
				// Keep stationary_variance synchronized
				stationary_variance = fitted_model.sill;

				
				std::cout << "[fit_variogram_from_ring] nugget=" << fitted_model.nugget
						  << " range=" << fitted_model.range
					      << " sill=" << fitted_model.sill << "\n";

				return true;
			}
			catch (const std::exception& e) {
				std::cerr << "[fit_variogram_from_ring] Fit failed: " << e.what() << "\n";
				return false;
			}
		}

		double compute_Euclidean_distance(unsigned z_i_index, /* index of the column within the IV_values ring encoding first sample -- i.e., z_i*/
											unsigned z_j_index /* Column encoding the second sample -- i.e., z_j */
											)
		{
			double sum_of_squares_accumulator = 0;

			// Sample all IV_values object apart from the first -- this stores dependent variable samples
			for (avtrax::IV_values* i = value_ring->next; i != value_ring; i = i->next) {

				int64_t z_i_plain_value = i->values[z_i_index];
				double z_i_reinterpreted = *((double*)&z_i_plain_value);
				int64_t z_j_plain_value = i->values[z_j_index];
				double z_j_reinterpreted = *((double*)&z_j_plain_value);

				const double delta = (*((double*)&i->values[z_i_index])) - (*((double*)&i->values[z_j_index]));

				sum_of_squares_accumulator += delta * delta;
			}

			return sqrtf(sum_of_squares_accumulator);
		}

		// Compute the Euclidean distance from a specified sample within the set to an 
		// arbitrary location in the parameter space. The components of the vector
		// specifying the same must be equivalent to the ordering of IV_values
		// objects in the value ring 
		double Euclidean_distance_x_0(unsigned z_i_index,
										Eigen::VectorXd x_0
										)
		{
			if (x_0.size() != parameter_space_dimension_count()) {
				printf("Inequivalency between variables in the vector passed as an argument and count of those in the value ring\n");
			}

			double sum_of_squares_accumulator = 0;
			unsigned j = 0;
			for (avtrax::IV_values* i = value_ring->next; i != value_ring; i = i->next) {

				int64_t v_copy = i->values[z_i_index];

				double delta = x_0[j] - *((double*)&(i->values[z_i_index]));
				sum_of_squares_accumulator += delta * delta;

				++j;
			}

			return sqrtf(sum_of_squares_accumulator);
		}

		//
		// The maximum Euclidean distance between two samples [z_i, z_j] is located. 
		// This is performed via exhaustive consulation of the compute_Euclidean_distance
		// function. The yielded result, denoted H, is utilized to compute the 
		// tolerance -- denoted by sigma -- that is passed as an argument to the 
		// empirical semivariogram function. 
		//
		//                                H
		//  | ( (i-j) - h) | < sigma < -------
		//                              2 N_p
		// 
		// Where N_p is a positive nonzero integer describing the number of partitions 
		// into which semivariogram function's range is divided.
		//
		/* ------------------------------------------------------------------- */
		double H()
		{
			double greatest_delta = 0;
			for (unsigned i = 0; i < value_ring->values.size(); i++) {
				for (unsigned j = 0; j < value_ring->values.size(); j++) {
					if (i != j) {
						const double delta = compute_Euclidean_distance(i, j);
						if (delta > greatest_delta) {
							greatest_delta = delta;
						}
					}
				}
			}

			return greatest_delta;
		}

		// The number of objects within the singly linked list is one greater
		// than the number of dimensions in the parameter space, for the initial 
		// object contains the entries of the dependent variable.
		/* ------------------------------------------------------------------- */
		unsigned parameter_space_dimension_count()
		{
			unsigned ret = 0;
			for (avtrax::IV_values* i = value_ring->next; i != value_ring; i = i->next) {
				++ret;
			}

			return ret;
		}

		avtrax::IV_values* single_sample_subordinate_ring(unsigned z_x_index)
		{
			avtrax::IV_values* ret = nullptr;

			unsigned i = 0;
			avtrax::IV_values* i_IV = value_ring;
			while (!(i_IV == value_ring && i != 0)) {

				avtrax::IV_values* value_copy = new avtrax::IV_values;
				value_copy->values.push_back(i_IV->values[z_x_index]);

				if (i == 0) {			// Initial element in singly linked list 
					ret = value_copy;   // Accordingly, assign the pointer to be returned to this object 
				}

				if (i_IV->next = value_ring) {  // Final element in the list before the return to the original object
												// Therefore, specify this object as the item to be returned
					value_copy->next = ret;
				}

				else {
					avtrax::IV_values* attachment_superordinate = ret;
					while (attachment_superordinate->next != nullptr) {
						attachment_superordinate = attachment_superordinate->next;
					}
					attachment_superordinate->next = value_copy;
				}

				i++;
				i_IV = i_IV->next;
			}
		}

		void append_sample_ring(avtrax::IV_values* append_to, avtrax::IV_values* appendment_target)
		{
			unsigned i = 0;
			avtrax::IV_values* i_IV = value_ring;
			while (!(i_IV == value_ring && i != 0)) {

				for (int64_t i_value : appendment_target->values) {
					append_to->values.push_back(i_value);
				}

				const avtrax::IV_values* appendment_target_copy = appendment_target;

				append_to = append_to->next;
				appendment_target = appendment_target->next;

				delete appendment_target_copy;

				i++;
				i_IV = i_IV->next;
			}
		}


		double Z_at(unsigned index)
		{
			int64_t value_plain = value_ring->values[index];
			double Z_recast = *(double*)&value_plain;

			return Z_recast;
		}



		//
		// Compute the averaged difference between the samples within the foremost
		// object pointer heading all layers such that the Euclidean distance 
		// between the same layers satisifes
		//
		// | h - (x_i - x_j) | < sigma
		//
		// where sigma is some preordained tolerance.
		//
		// In other words, compute the average difference between two values
		// separated by a distance approimately equal to h within the margin
		// sigma.
		/* ------------------------------------------------------------------- */
		double empirical_semivariogram(double h, double sigma) 
		{

			return fitted_model.gamma_of(h);

			double accumulator = 0;
			unsigned N_absolute = 0;

			// Iterate through values in the first IV_values element in the 
			// singly linked list. There exists consistency between the count of 
			// samples in this elements and all others in the list, so only 
			// iteration through the first element is required to sample all 
			// Euclidean distances

			for (unsigned i = 0; i < value_ring->values.size(); i++) {



				// Sample for all other layers except o=i
				for (unsigned o = 0; o < value_ring->values.size(); o++) {

					if (!(o == i)) {
						const double delta = compute_Euclidean_distance(i, o);

						if (abs(delta - h) < sigma) {

							double Z_i = Z_at(i);
							double Z_j = Z_at(o);

							double Z_difference = (Z_i - Z_j);
							accumulator += Z_difference * Z_difference;

							//accumulator += compute_Euclidean_distance(i, o);
							N_absolute++;
						}
					}
				}
			}

			double ret = ((double)1.0F / (double)2.0F) * accumulator / ((double)N_absolute);
			return ret;
		}

		double dependent_mean()
		{
			double accumulator = 0;
			for (unsigned i = 0; i < value_ring->values.size(); i++) {
				accumulator += Z_at(i);
			}

			return (accumulator / ((double)value_ring->values.size()));
		}
#if 1
		double apogee_sample_variance_from_ring() {

			std::size_t n = 0;
			double mean = dependent_mean();
			double M2 = 0.0;

			for (int64_t bits : value_ring->values) {
				double x = *(double*)&bits;

				if (!std::isfinite(x)) continue;
				++n;
				double delta = x - mean;
				mean += delta / static_cast<double>(n);
				double delta2 = x - mean;
				M2 += delta * delta2;
			}

			if (n < 2) return std::numeric_limits<double>::quiet_NaN();
			return M2 / static_cast<double>(n - 1);
		}


#endif
		//
		// This implements the Covariance Function -- i.e., C(z_i, z_j).
		// This is both useful and indispensably essential, for the procedure
		// of Kriging requires the same. Specifically, the calculation is performed
		// according to the equality
		//
		//  C(s_1, s_2) = sigma^2 - gamma(s_1, s_2) 
		// 
		// N.b., this relies on the assumption of stationarity -- i.e., 
		// 
		//    C(s_1, s_1) = Var(s_1) = C(s_2, s_2) = Var(s_2)
		// 
		// This quantity is taken as an argument, for this allows a more
		// flexibly useful external specification. 
		//
		/* ------------------------------------------------------------------- */
		double C(unsigned z_i_index, unsigned z_j_index)
		{

			if (z_i_index == z_j_index) {
				return stationary_variance;
			}

			// Count of intervals into which the range of the covariance function is partitioned 
			static constexpr unsigned N_p = 10;

			// Maximum Euclidean distance among the locations at which any two samples 
			// in the set thereof were taken
			const double H_hat = this->H();

			// This encodes a tolerance passed as an argument to the Empirical Semivariogram Function; 
			// it is distinct from the standard deviation; 
			const double sigma = H_hat
				/ //---------------
				(2 * N_p)
				;

			const double h = compute_Euclidean_distance(z_i_index, z_j_index);

			const double gamma = empirical_semivariogram(h, sigma);

			// Via the formula in the above description
			return stationary_variance - gamma;
		}

		// Same as above, but for an externally supplied point in the sample space
		double C_external(unsigned z_i_index, Eigen::VectorXd x_0)
		{
			static constexpr unsigned N_p = 10;
			const double H_hat = this->H();

			const double sigma = H_hat
				/ //---------------
				(2 * N_p)
				;

			const double h = Euclidean_distance_x_0(z_i_index, x_0);
			const double gamma = empirical_semivariogram(h, sigma);

			return stationary_variance - gamma;
		}

		void precompute_square_symmetrical_covariance_matrix()
		{
			for (unsigned r_i = 0; r_i < value_ring->values.size(); r_i++) {
				for (unsigned c_i = 0; c_i < value_ring->values.size(); c_i++) {

					precomputed_square_symmetrical_covariance_matrix(r_i, c_i) = C(r_i, c_i);

				}
			}
		}

		// Compute the column vector -- i.e., N_s by 1 matrix, where N_s is the
		// number of samples z_x -- representing the Kriging weights. 
		/* ------------------------------------------------------------------- */
		Eigen::MatrixXd Kriging_weights(Eigen::VectorXd x_0)
		{
			const unsigned N_samples = value_ring->values.size();

			// Construct an N_s by N_s matrix, where N_s is the number of samples z_x
			Eigen::MatrixXd covariance_component(N_samples,   // Rows -- i.e., m
				N_samples    // Columns -- i.e., n
			);

			for (unsigned r_i = 0; r_i < value_ring->values.size(); r_i++) {
				for (unsigned c_i = 0; c_i < value_ring->values.size(); c_i++) {

					covariance_component(r_i, c_i) = C(r_i, c_i);

				}
			}

			//covariance_component = precomputed_square_symmetrical_covariance_matrix;

			//std::cout << "(Kriging Weights): Square Symmetrical Covariance Matrix:\n\n" << covariance_component << "\n";

			Eigen::MatrixXd novel_covariance_component(N_samples, 1);

			for (unsigned r_i = 0; r_i < value_ring->values.size(); r_i++) {
				novel_covariance_component(r_i, 0) = C_external(r_i, x_0);
			}

			//std::cout << "(Kriging Weights): Novel Covariance Matrix:\n\n" << novel_covariance_component << "\n";

			Eigen::MatrixXd ret(N_samples, 1);
			ret = covariance_component.inverse() * novel_covariance_component;
			return ret;
		}

		// Kriging interpolation at x_0
		double Z_hat_x_0(Eigen::VectorXd x_0)
		{

			Eigen::MatrixXd sample_column_matrix(value_ring->values.size(), 1);

			for (unsigned r_i = 0; r_i < value_ring->values.size(); r_i++) {
				sample_column_matrix(r_i, 0) = *((double*)&(value_ring->values[r_i]));
			}

			Eigen::MatrixXd weights = Kriging_weights(x_0);

			//std::cout << "Kriging Weights: \n\n" << weights << "\n";

			//std::cout << "Sample Column Matrix: \n\n" << sample_column_matrix << "\n\n";

			auto ret = (sample_column_matrix.transpose() * weights);
			std::cout << "Interpolation: " << ret << "\n";

			double r = 0;

			r = ret(0);

			return r;

		}

		// ---------------------------------------------------------------------
		


		// Use the fitted spherical variogram -> covariance.
		// Note: cov_of(0) = sill - nugget (structural variance).
		// We ADD the nugget only on the diagonal of K (data noise/jitter).
		double C_modeled(unsigned i, unsigned j) {
			double h = (i == j) ? 0.0 : compute_Euclidean_distance(i, j);
			double c = fitted_model.cov_of(h);
			if (i == j) c += fitted_model.nugget;   // diagonal only
			return c;
		}

		double C_modeled_external(unsigned i, const Eigen::VectorXd& x0) {
			const double h = Euclidean_distance_x_0(i, x0);
			return fitted_model.cov_of(h);          // no nugget between distinct locations
		}

		struct KrigeResult {
			double mean;
			double var;            // predictive variance (latent field)
			Eigen::VectorXd w;     // weights
			double lagrange = 0.0; // only for ordinary kriging
		};

		// Build y vector from your ring
		inline Eigen::VectorXd y_from_ring(const avtrax::IV_values* head) {
			const int N = static_cast<int>(head->values.size());
			Eigen::VectorXd y(N);
			for (int i = 0; i < N; ++i) {
				const int64_t bits = head->values[i];
				double val; std::memcpy(&val, &bits, sizeof(double)); // alias-safe
				y(i) = val;
			}
			return y;
		}

		// Simple kriging: mean assumed known (here zero; use de-meaned y if needed)
		KrigeResult krige_simple_modeled(const Eigen::VectorXd& x0)  {
			const int N = static_cast<int>(value_ring->values.size());
			Eigen::MatrixXd K(N, N);
			for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) K(i, j) = C_modeled(i, j);

			// small numerical jitter
			const double jitter = 1e-8 * std::max(1.0, fitted_model.sill);
			K.diagonal().array() += jitter;

			Eigen::VectorXd kstar(N);
			for (int i = 0; i < N; ++i) kstar(i) = C_modeled_external(i, x0);

			Eigen::VectorXd y = y_from_ring(value_ring);

			// Solve K alpha = y;  mean = k*^T alpha
			Eigen::LLT<Eigen::MatrixXd> chol(K);
			if (chol.info() != Eigen::Success) {
				Eigen::LDLT<Eigen::MatrixXd> ldlt(K);
				Eigen::VectorXd alpha = ldlt.solve(y);
				Eigen::VectorXd w = ldlt.solve(kstar); // = K^{-1} k*
				const double mu = kstar.dot(alpha);
				const double kss = fitted_model.cov_of(0.0); // latent variance (sill - nugget)
				const double var = std::max(0.0, kss - kstar.dot(w));
				return { mu, var, w, 0.0 };
			}
			Eigen::VectorXd alpha = chol.solve(y);
			Eigen::VectorXd w = chol.solve(kstar);
			const double mu = kstar.dot(alpha);
			const double kss = fitted_model.cov_of(0.0);     // latent variance
			const double var = std::max(0.0, kss - kstar.dot(w));
			return { mu, var, w, 0.0 };
		}

		// Ordinary kriging: unbiasedness (sum w_i = 1)
		KrigeResult krige_ordinary_modeled(const Eigen::VectorXd& x0) {
			const int N = static_cast<int>(value_ring->values.size());
			Eigen::MatrixXd K(N, N);
			for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) K(i, j) = C_modeled(i, j);
			const double jitter = 1e-8 * std::max(1.0, fitted_model.sill);
			K.diagonal().array() += jitter;

			Eigen::VectorXd kstar(N);
			for (int i = 0; i < N; ++i) kstar(i) = C_modeled_external(i, x0);

			// Augmented system
			Eigen::MatrixXd A(N + 1, N + 1); A.setZero();
			A.topLeftCorner(N, N) = K;
			A.topRightCorner(N, 1).setOnes();
			A.bottomLeftCorner(1, N).setOnes();

			Eigen::VectorXd b(N + 1); b.head(N) = kstar; b(N) = 1.0;

			Eigen::LDLT<Eigen::MatrixXd> ldlt(A);          // robust for semidefinite
			Eigen::VectorXd sol = ldlt.solve(b);
			Eigen::VectorXd w = sol.head(N);
			double lambda = sol(N);                   // Lagrange multiplier

			Eigen::VectorXd y = y_from_ring(value_ring);
			const double mu = w.dot(y);

			// variance (latent field): σ^2 = C(0) - w^T k* + λ
			const double kss = fitted_model.cov_of(0.0);
			const double var = std::max(0.0, kss - w.dot(kstar) + lambda);

			return { mu, var, w, lambda };
		}
	};



};

#endif