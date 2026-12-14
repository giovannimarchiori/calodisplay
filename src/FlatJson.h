/******************************************************************************/
// Event display for the ALLEGRO detector for FCC-ee
// author: Giovanni Marchiori (giovanni.marchiori@cern.ch)
//
// namespace FlatJson: reading of a JSON file containing a single object whose
// values are numbers, strings or arrays of numbers (as the file with the
// constants of the geometry, see DetectorGeometry::readConstants)
//
/******************************************************************************/

#ifndef FLATJSON_H
#define FLATJSON_H

#include <map>
#include <string>
#include <vector>

namespace FlatJson
{
  // a value of the object: numbers (one for a number, any for an array of
  // numbers), a string, or something else (true, false, null, a nested object
  // or an array that does not contain only numbers), which is skipped
  struct Value
  {
    enum class Type { Number, NumberArray, String, Other };
    Type type = Type::Other;
    std::vector<double> numbers;
    std::string string;
  };

  // parse the text of a JSON object into its keys and values; returns false,
  // with the reason in error, if the text is not a valid JSON object
  bool parse(const std::string& text, std::map<std::string, Value>& values, std::string& error);
}

#endif
