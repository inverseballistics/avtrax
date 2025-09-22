#ifndef FLIGHT_RECORD_TRACKING_HPP__
#define FLIGHT_RECORD_TRACKING_HPP__

#include "Projectile/AVTRAX_utilities.hpp"

namespace avtrax {

	class IV_values {
	public:
		std::vector<int64_t> values;
		std::string ident;
		avtrax::IV_values* next        { nullptr };
	};

	class flight_record_tracking {
	private:
		std::vector<avtrax::flight_report> real_flight_reports;
		std::vector<avtrax::flight_report> simulated_flight_reports;
		
	public:
		avtrax::IV_values access_variables( bool real_versus_simulated,          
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
						const int64_t iteration_value = *( (int64_t*) i.get_variable_by_name(ident) );
						ret.values.push_back(iteration_value);
					}
				}
			} 
			else {

				for (avtrax::flight_report i : simulated_flight_reports) {
					if (!report_exclusion(ident, i)) {
						const int64_t iteration_value = *( (int64_t*) i.get_variable_by_name(ident) );
						ret.values.push_back(iteration_value);
					}
				}
			}

			return ret;
		}

		void* build_variable_value_ring( bool real_versus_simulated, 
			                             std::vector<std::string> variable_identifiers,
										 std::map< std::string, std::function< bool(std::string, avtrax::flight_report) >> exclusion_map														
									  )
		{
			avtrax::IV_values* ret;

			for (unsigned i = 0; i < variable_identifiers.size(); i++) {

				avtrax::IV_values* local_independent_variable_samples =
						    	       new avtrax::IV_values(this->access_variables(real_versus_simulated,
																					variable_identifiers[i],
																					exclusion_map[variable_identifiers[i]]
																				   )
														    )
															;

				if ( i==0 ) {
					ret = local_independent_variable_samples;

				} else {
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

			

			return (void*)ret;
		}

		void add_simulated_report(avtrax::flight_report novel_report) {
			simulated_flight_reports.push_back(novel_report);
		}
		
	};

	//class simulation_metamodel {
	//public:

	//	// The first IV_values object in the value ring encodes the dependent variable -- 
	//	// this accords with the univariate quality of the model
	//	avtrax::IV_values* value_ring; 

	//	simulation_metamodel(avtrax::IV_values* n_value_ring) : value_ring(n_value_ring)
	//	{
	//		// Ensure equality of the number of variable samples in each object
	//		const unsigned initial_variable_sample_count = n_value_ring->values.size();

	//		void* initial_object = n_value_ring;

	//		for (avtrax::IV_values* i_value = n_value_ring->next; i_value != initial_object; i_value = i_value->next) {

	//			printf("%p\n", i_value);

	//			if (i_value->values.size() != initial_variable_sample_count) {
	//				printf("inequivalence among the counts of variables from the current IV_values object (%p) to the first (%p)\n", 
	//					   i_value,
	//					   initial_object
	//				       );
	//			}
	//		}
	//	}

	//	double compute_Euclidean_distance(unsigned z_i_index,
	//									  /* index of the column within the IV_values ring encoding first sample -- i.e., z_i*/

	//									  unsigned z_j_index
	//		                              /* Column encoding the second sample -- i.e., z_j */
	//								      ) 
	//	{
	//		double sum_of_squares_accumulator = 0;
	//		
	//		// Sample all IV_values object apart from the first -- this stores dependent variabe samples
	//		for (avtrax::IV_values* i = value_ring->next; i != value_ring; i = i->next) {
	//			sum_of_squares_accumulator += ( * ( (double*) i->values[z_i_index] )  ) - ( * ( (double*) i->values[z_j_index] ) );
	//		}

	//		return sqrtf(sum_of_squares_accumulator);
	//	}

	//	avtrax::IV_values* single_sample_subordinate_ring(unsigned z_x_index)
	//	{
	//		avtrax::IV_values* ret = nullptr;
	//		
	//		unsigned i = 0;
	//		avtrax::IV_values* i_IV = value_ring;
	//		while ( !(i_IV == value_ring && i != 0) ) {
	//			
	//			avtrax::IV_values* value_copy = new avtrax::IV_values;
	//			value_copy->values.push_back(i_IV->values[z_x_index]);

	//			if ( i == 0 ) {			// Initial element in singly linked list 
	//				ret = value_copy;   // Accordingly, assign the pointer to be returned to this object 
	//			}
	//			
	//			if (i_IV->next = value_ring) {  // Final element in the list before the return to the original object
	//				                            // Therefore, specify this object as the item to be returned
	//				value_copy -> next = ret;
	//			}                               

	//			else {
	//				avtrax::IV_values* attachment_superordinate = ret;
	//				while (attachment_superordinate->next != nullptr) {
	//					attachment_superordinate = attachment_superordinate->next;
	//				}
	//				attachment_superordinate->next = value_copy;
	//			}

	//			i++;
	//			i_IV = i_IV -> next;
	//		}
	//	}

	//	void append_sample_ring(avtrax::IV_values* append_to, avtrax::IV_values* appendment_target)
	//	{
	//		unsigned i = 0;
	//		avtrax::IV_values* i_IV = value_ring;
	//		while ( ! (i_IV == value_ring && i != 0)) {

	//			for (int64_t i_value : appendment_target->values) {
	//				append_to->values.push_back(i_value);
 //				}

	//			const avtrax::IV_values* appendment_target_copy = appendment_target;

	//			append_to = append_to -> next;
	//			appendment_target = appendment_target -> next;

	//			delete appendment_target_copy; 

	//			i++;
	//			i_IV = i_IV -> next;
	//		}
	//	}
	//		
	//	//
	//	// Compute the averaged difference between the samles within the foremost
	//	// object pointer heading all layers such that the Euclidean distance 
	//	// between the same layers satisifes
	//	//
	//	// | h - (x_i - x_j) | < sigma
	//	//
	//	// where sigma is some preordained tolerance.
	//	//
	//	// In other words, compute the average difference between two values
	//	// separated by a distance approimately equal to h within the margin
	//	// sigma.
	//	/* ------------------------------------------------------------------- */
	//	double empirical_semivariogram(double h, double sigma) {

	//		double accumulator = 0;
	//		unsigned N_absolute = 0;

	//		// Iterate through values in the first IV_values element in the 
	//		// singly linked list. There exists consistency between the count of 
	//		// samples in this elements and all others in the list, so only 
	//		// iteration through the first element is required to sample all 
	//		// Euclidean distances


	//		for (unsigned i = 0; i < value_ring -> values.size(); i++) {

	//			

	//			// Sample for all other layers except o=i
	//			for (unsigned o = 0; o < value_ring -> values.size(); o++) {

	//				if ( !(o == i) ) {
	//					const double delta = compute_Euclidean_distance(i, o);

	//					if ( abs(delta - h) < sigma ) {
	//						accumulator +=  (    (double)(value_ring -> values[i]) - (double)(value_ring -> values[o])    );
	//						N_absolute++;
	//					}
	//				}
	//			}
	//		}

	//		return ( (double)1.0F / (double)2.0F ) * accumulator / ( (double) N_absolute );
		}
	};

}



#endif
