/*
 * random_source_wrapper.h
 *
 *  Created on: Mar 30, 2019
 *      Author: alexander
 */

#ifndef UTILITIES_RANDOM_SOURCE_WRAPPER_H_
#define UTILITIES_RANDOM_SOURCE_WRAPPER_H_

#include <cstdint>
#include <iostream>
#include <random>
#include <cstdint>

#include "../Utilities/DBG.h"
#include "../Utilities/digit_utilities.h"


namespace owj {


template<typename _IntType = int16_t>
int random_source_wrapper(_IntType high, _IntType low)
{
    std::random_device rd;
    std::mt19937 generator(rd());
    std::uniform_int_distribution<long> r(low, high);


    _IntType ret = r(generator);
    return ret;
}

double normal_wrapper(double mu, double sigma)
{
	std::random_device rd;
	std::mt19937 generator(rd());

	std::normal_distribution<> d{ mu, sigma };
	return d(generator);
}

template<typename _IntType = int16_t>
_IntType random_range_bisect(_IntType range)
{
	if (range == 0) return 0;
	_IntType subrange = 0;
	while(1) {
		subrange = owj::random_source_wrapper<_IntType>(range, 0);
		if(subrange != 0) break;
	}

	return subrange;
}

template<typename _IntType = int16_t>
_IntType constrained_range_bisect(_IntType range, _IntType constraint)
{
	if ((constraint*2) < range) {
		DBGLN("Specified constraint size (%i) insufficient for specified range (%i)", constraint, range);
	}

	if ((range/2) == constraint) {
		return constraint;
	}

	_IntType range_min = 0;
	if (constraint < range) {
		range_min = range - constraint;

		/*
		 * Subranges must not require a complement larger than the constraint to fill the remaining space.
		 * Smallest possible subrange + constraint should equal complete range.
		 *
		 * e.g. if range is 10 and constraint is 6, smallest range size is 4.
		 */
	}

	DBGLN("Lower range limit: %i", range_min);

	_IntType subrange = 0;
	uint16_t u=0;
	while(u == 0) {
		subrange = owj::random_range_bisect(range);
		DBG("Candidate subrange: %i, constraint/minimum: %i, %i, range: %i\n", subrange, constraint, range_min, range);
		if ((subrange <= constraint) && (subrange >= range_min)) {
			DBG("Satisfactory\n");
			u++;
		}
	}

	DBG("Returning\n");
	return subrange;
}

uint8_t random_digit()
{
	uint8_t c = owj::random_source_wrapper<uint8_t>(9, 0);
	if (!owj::is_digit<uint8_t>(c)) {
		DBGLN("value returned by random_source_wrapper does not qualify as digit");
		return 0;
	}
	return c;
}

std::vector<uint16_t> random_digit_sequence(uint8_t sequence_length) {
	std::vector<uint16_t> random_digits;
	for(uint16_t i=0; i<sequence_length; i++) {
		uint16_t t = owj::random_source_wrapper(9, 1);
		DBGLN("in-loop random: %i", t);
		random_digits.push_back(t);
	}

	return random_digits;
}

}
#endif /* UTILITIES_RANDOM_SOURCE_WRAPPER_H_ */
