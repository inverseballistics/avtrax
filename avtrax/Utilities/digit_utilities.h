/*
 * digit_utilities.h
 *
 *  Created on: Apr 15, 2019
 *      Author: alexander
 */

#ifndef UTILITIES_DIGIT_UTILITIES_H_
#define UTILITIES_DIGIT_UTILITIES_H_

#include <cfenv>
#include <utility>

namespace owj {


template<typename _IntType>
bool is_digit(_IntType input)
{
	if (   input == 0
	    || input == 1
		|| input == 2
		|| input == 3
	    || input == 4
		|| input == 5
		|| input == 6
		|| input == 7
		|| input == 8
		|| input == 9
	    ) return true;
	else return false;
}

std::string convert_to_string(uint8_t digit)
{
	// If it works...
	if(digit == 0) return std::string("0");
	if(digit == 1) return std::string("1");
	if(digit == 2) return std::string("2");
	if(digit == 3) return std::string("3");
	if(digit == 4) return std::string("4");
	if(digit == 5) return std::string("5");
	if(digit == 6) return std::string("6");
	if(digit == 7) return std::string("7");
	if(digit == 8) return std::string("8");
	if(digit == 9) return std::string("9");

	DBGLN("Invalid digit specification: %i", digit);
	return std::string("invalid");
}

/*
 * Address elements of a grid via a continuous index. Index is row-based.
 * (i.e. the initial element of a row is immediately subsequent to the final
 * element of the row above it.)
 * -------------------------------------------------------------------------- */
std::pair<uint16_t, uint16_t> index_to_grid(uint16_t index, uint16_t rows, uint16_t columns)
{
	std::pair<uint16_t, uint16_t> ret = std::make_pair(0, 0);
	if(rows > 0 && columns > 0) {
		if(index < rows*columns) {
			uint16_t row = index / columns;
			ret.first = row;
			ret.second = index % columns;

		} else {
			DBGLN("Specified index out of range: %i", index);
		}
	}
	return ret;
}

template<typename _IntType>
uint8_t get_size(_IntType input)
{
	if (input >= 0  && input < 10) return 1;
	if (input > 9   && input < 100) return 2;
	if (input > 99  && input < 1000) return 3;
	if (input > 999 && input < 10000) return 4;

	return 0;
}

/*
void splitNumber(std::vector<int>& digits, int number) {
  if (0 == number) {
    digits.push_back(0);
  } else {
    while (number != 0) {
      int last = number % 10;
      digits.push_back(last);
      number = (number - last) / 10;
    }
  }
}
*/

uint8_t extract_digit(uint16_t number, uint16_t index)
{
	const uint16_t shifted_down = number / pow(10, index);
	return shifted_down % 10;
}

std::vector<uint8_t> split_into_digits(uint16_t input)
{
	std::vector<uint8_t> ret;
	for (uint16_t i=0; i<get_size(input); i++) {
		ret.push_back(extract_digit(input, i));
	}

	return ret;
}

uint16_t recompile_to_int(std::vector<uint8_t> digits)
{
	uint16_t ret = 0;
	for(uint16_t i=0; i<digits.size(); i++) {
		ret += (pow(10, i) * digits[i]);
	}

	return ret;
}

std::string whole_int_to_string(uint16_t value)
{
	std::string ret;
	std::vector<uint8_t> split_value = owj::split_into_digits(value);
	for(uint16_t i=0; i<split_value.size(); i++) {
			const uint16_t ri = split_value.size() - (i+1);
			ret.append(owj::convert_to_string(split_value[ri]));
	}

	return ret;
}

void draw_floating_point(cv::Mat* target, double value, cv::Point text_origin, int height)
{
	static constexpr int precision = 5;

	int rprev = std::fegetround();
	DBGLN("rounding mode is %i", rprev);

	std::fesetround(FE_TOWARDZERO);
	DBGLN("rounding mode is %i", std::fegetround());
	int nb = std::nearbyint(value);
	DBGLN("Rounded: %i", nb);
	double fraction = value - (double)nb;
	DBGLN("Fraction: %f", fraction);
	
	std::fesetround(FE_DOWNWARD);
	DBGLN("rounding mode is %i", std::fegetround());

	fraction = fraction * pow(10, precision);
	int fraction_int = std::nearbyint(fraction);

	std::fesetround(rprev);
	DBGLN("rounding mode is %i", std::fegetround());

	std::string front; 
	if (nb < 0) {
		front.append("-");
		nb = -nb;
	} 

	front.append(owj::whole_int_to_string(nb));
	front.append(".");
	front.append(owj::whole_int_to_string(fraction_int));

	cv::putText(*target, front, text_origin, 1, cv::getFontScaleFromHeight(1, height), cv::Scalar(255, 255, 255, 255), 1, cv::LINE_AA);
}
/*
uint8_t get_single_digit(uint16_t input, uint8_t index)
{
	std::vector<int> digits;
	splitNumber(digits, input);
	return digits[index-1];
}
*/

}




#endif /* UTILITIES_DIGIT_UTILITIES_H_ */
