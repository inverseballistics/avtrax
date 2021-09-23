/*
 * round_to_interval.h
 *
 *  Created on: Sep 17, 2019
 *      Author: alexander
 */

#ifndef UTILITIES_ROUND_TO_INTERVAL_H_
#define UTILITIES_ROUND_TO_INTERVAL_H_

#include <opencv2/core.hpp>
#include <opencv2/core/mat.hpp>
#include <opencv2/imgproc.hpp>
#include <opencv2/highgui.hpp>
#include <opencv2/core/mat.hpp>
#include <opencv2/core/types_c.h>
#include "random_source_wrapper.h"
#include "DBG.h"

namespace owj {
/*
 * Iterate through a sequential, multidimensional vector and return the element
 * that is a number of cross-vector iterations from the start equal to distance
 * --------------------------------------------------------------------------- */
uint16_t find_subvector_containing(std::vector<std::vector<uint16_t>> range, uint16_t distance)
{
	uint16_t total_iterations = 0;
	for (uint16_t i=0; i<range.size(); i++) {
		for (uint16_t o=0; o<range[i].size(); o++) {
			if (total_iterations == distance) {
				return i;
			}

			total_iterations++;
		}
	}

	return 0;
}

/*
 * Rearrange the elements of a vector in such a way that the shortest 
 * elements are at the first (0) index. Length increases with index.
 * --------------------------------------------------------------------------- */
void sort_vector(std::vector<std::string>* src)
{
	if (src) {
		for (int16_t i = 0; i < (src->size() - 1); i++) {
			if ((*src)[i].size() > (*src)[i + 1].size())
			{
				std::string temp = (*src)[i];
				(*src)[i] = (*src)[i + 1];
				(*src)[i + 1] = temp;

				i = -1;
			}
		}

	} else {
		DBGLN("null pointer to new vector");
	}
}

/*
 * Iterate through a sequential, multidimensional series of vectors, find
 * location -- in total iterations -- indexed by distance, and return the
 * distance from it to the start of its respective sub-vector
 * (i.e. its index)
 * --------------------------------------------------------------------------- */
uint16_t distance_from_subvector_start(std::vector<std::vector<uint16_t>> range, uint16_t distance)
{
	uint16_t total_iterations = 0;

	for (uint16_t i=0; i<range.size(); i++) {
		for (uint16_t o=0; o<(range[i]).size(); o++) {
			if (total_iterations == distance) {
				return o;
			}

			total_iterations++;
		}
	}

	return 0;
}


/*
 * Similar to above, but locates distance to end of respective sub-vector
 * rather than front. Value returned by this function + position of
 * distance in respective sub-vector should be the index of the last
 * element of the same.
 * --------------------------------------------------------------------------- */
uint16_t distance_from_subvector_end(std::vector<std::vector<uint16_t>> range, uint16_t distance)
{
	uint16_t total_iterations = 0;
	for (uint16_t i=0; i<range.size(); i++) {
		for (uint16_t o=0; o<range[i].size(); o++) {
			if (total_iterations == distance) {
				return ((range[i].size() - 1) - o);
			}

			total_iterations++;
		}
	}

	return 0;
}

/*
 * Extract inclusive subrange of sub-vectors starting with index lower and
 * ending with index upper
 * --------------------------------------------------------------------------- */
std::vector<std::vector<uint16_t>> subvector_range_extract(std::vector<std::vector<uint16_t>> range,
														   uint16_t lower,
														   uint16_t upper)
{
	std::vector<std::vector<uint16_t>> ret;

	for (uint16_t i=lower; i<=upper; i++) {
		ret.push_back(range[i]);
	}

	return ret;
}

/*
 * Extract inclusive subrange of sub-vectors bounded by sub-vectors adjacent
 * to limit_lower and limit_upper
 * --------------------------------------------------------------------------- */
std::vector<std::vector<uint16_t>> subvector_distance_extract(std::vector<std::vector<uint16_t>> range,
		                                                     uint16_t lower,
															 uint16_t upper)
{
	DBGLN("!!!");
	std::vector<std::vector<uint16_t>> ret;
	const uint16_t index_lower_bound = find_subvector_containing(range, lower);
	const uint16_t index_upper_bound = find_subvector_containing(range, upper);

	if (upper != 0 && lower != (range.size()-1)) {
		DBGLN("Check passed");
		DBGLN("index_lower_bound: %i | index_upper_bound: %i", index_lower_bound, index_upper_bound);
		DBGLN("Range size: %i", range.size());
		ret = subvector_range_extract(range, index_lower_bound, index_upper_bound);
	}

	return ret;
}

/*
 * Return the count of every element in a multidimensional vector
 * --------------------------------------------------------------------------- */
uint16_t vector_set_total_length(std::vector<std::vector<uint16_t>> multi_vector)
{
	uint16_t ret = 0;
	for (uint16_t i=0; i<multi_vector.size(); i++) {
		for (uint16_t o=0; o<multi_vector[i].size(); o++) {
			ret++;
		}
	}

	DBGLN("VSTL: length is %i", ret);

	return ret;
}

/*
 * Return the count of every element in an individual vector
 * --------------------------------------------------------------------------- */
uint16_t vector_total_length(std::vector<uint16_t> vector)
{
	uint16_t ret=0;
	for (uint16_t i=0; i<vector.size(); i++) {
		ret++;
	}

	DBGLN("VTL: length is %i", ret);

	return ret;
}

/*
 * Return length of largest string within overall vector
 * --------------------------------------------------------------------------- */
uint16_t string_set_max_length(std::vector<std::string> string_set)
{
	uint16_t max = 0;
	for (uint16_t i = 0; i < string_set.size(); i++) {
		if (string_set[i].size() > max) {
			max = string_set[i].size();
		}
	}

	return max;
}

/*
 * Templatated version of the above function
 * --------------------------------------------------------------------------- */
template<typename _Tp>
uint16_t vector_total_length(std::vector<_Tp> vector)
{
	uint16_t ret = 0;
	for (uint16_t i = 0; i < vector.size(); i++) {
		ret++;
	}

	DBGLN("VTL: length is %i", ret);
	return ret;
}

/*
 * Return length of largest sub-vector within super-vector
 * --------------------------------------------------------------------------- */
template<typename _Tp>
uint16_t vector_set_max_length(std::vector<std::vector<_Tp>> reference_vector)
{
	uint16_t max = 0;
	for (uint16_t i=0; i<reference_vector.size(); i++) {
		if (reference_vector[i].size() > max) {
			max = reference_vector[i].size();
		}
	}

	return max;
}

/*
 * Resize a vector such that the count of every element in the new vector
 * equals new_size. Use rounding-based sub-sampling (or super-sampling)
 * to determine values of new elements
 * --------------------------------------------------------------------------- */
std::vector<uint16_t> resize_individual_vector(std::vector<uint16_t> original, uint16_t new_size)
{
	std::vector<uint16_t> ret;
	const double old_new_ratio = ((double)original.size()) / ((double)new_size);

	for (uint16_t i=0; i<new_size; i++) {
		const uint16_t original_vector_index = (uint16_t)(old_new_ratio * ((double)i));
		ret.push_back(original[original_vector_index]);
	}

	return ret;
}

/* Take a set of sequential vectors and re-map them to a dissimilarly sized
 * interval, such that the count of all elements equals new_interval
 * --------------------------------------------------------------------------- */
std::vector<std::vector<uint16_t>> remap_to_new_interval(std::vector<std::vector<uint16_t>> original_vector_set,
														 uint16_t new_interval)
{
	uint16_t original_set_total_length = vector_set_total_length(original_vector_set);
	const double new_old_ratio = ((double)new_interval) / ((double)original_set_total_length);

	std::vector<std::vector<uint16_t>> ret;

	for (std::vector<uint16_t> local_vector : original_vector_set) {
		uint16_t lv_length_after_remap = (uint16_t)((double)local_vector.size() * new_old_ratio);
		std::vector<uint16_t> local_remapped = owj::resize_individual_vector(local_vector, lv_length_after_remap);

		ret.push_back(local_remapped);
	}

	return ret;
}

/*
 * Insert a continuous series of sub-vectors into a multidimensional vector.
 * Ensure all elements are inserted in a region defined by
 * interval + original.size() (upon function entry)
 * --------------------------------------------------------------------------- */
void bounded_vector_insert( std::vector<std::vector<uint16_t>>* original,
							std::vector<std::vector<uint16_t>> sub_vector,
							uint16_t interval_size
							)
{
	if (original) {
		uint16_t acc = 0;
		for (uint16_t i=0; i<sub_vector.size(); i++) {
			std::vector<uint16_t> lv;
			for (uint16_t o=0; o<(sub_vector[i]).size(); o++) {
				if (acc < interval_size) {
					lv.push_back(sub_vector[i][o]);
				}
				acc++;
			}
			original->push_back(lv);
		}

		for (uint16_t i=acc; i<interval_size; i++) {
			(*original)[original->size()-1].push_back(-1);
		}

	} else {
		DBGLN("null pointer to original (insertion-side) vector");
	}
}

/*
 * This is for the vector rounding function. Finds last vector of the series
 * that will be compressed expanded to fill current interval, end of which
 * is denoted by distance.
 * --------------------------------------------------------------------------- */
uint16_t find_last_subvector_to_join(std::vector<std::vector<uint16_t>> range, uint16_t distance)
{
	const uint16_t adjacent_subvector_index = owj::find_subvector_containing(range, distance);
	const uint16_t distance_to_start = owj::distance_from_subvector_start(range, distance);
	const uint16_t distance_to_end = owj::distance_from_subvector_end(range, distance);

	if (distance_to_end < distance_to_start) {
		return adjacent_subvector_index;
	} else if (adjacent_subvector_index != 0) {
		return adjacent_subvector_index-1;
	}

	return 0;
}

std::vector<std::vector<uint16_t>> round_to_interval(std::vector<std::vector<uint16_t>> original,
		                                             uint16_t divisions
													 )
{
	std::vector<std::vector<uint16_t>> ret;

	const uint16_t total_size = owj::vector_set_total_length(original);
	const uint16_t interval_size = total_size / divisions;

	uint16_t first_subvector_to_join = 0;
	for (uint16_t c_index = (interval_size - 1); c_index <= total_size; c_index += interval_size) {

		// Index
		const uint16_t index_adjacent_to_current_interval_end = owj::find_subvector_containing(original, c_index);
		DBGLN("Index of sub-vector adjacent to current interval end: %i", index_adjacent_to_current_interval_end);

		// Examine / Decision
		const uint16_t last_subvector_to_join = owj::find_last_subvector_to_join(original, c_index);
		DBGLN("Index of last sub-vector in series to extract: %i", last_subvector_to_join);

		// Extraction
		std::vector<std::vector<uint16_t>> extracted_range
		= owj::subvector_range_extract(original,
				                       first_subvector_to_join,
									   last_subvector_to_join);
		DBGLN("Length of extracted sub-vector is %i", extracted_range.size());

		// Compression
		extracted_range = owj::remap_to_new_interval(extracted_range, interval_size);

		// Insertion
		owj::bounded_vector_insert(&ret, extracted_range, interval_size);

		first_subvector_to_join = last_subvector_to_join + 1;
	}

	return ret;
}

}



#endif /* UTILITIES_ROUND_TO_INTERVAL_H_ */
