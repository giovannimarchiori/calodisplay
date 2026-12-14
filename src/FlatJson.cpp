/******************************************************************************/
// Event display for the ALLEGRO detector for FCC-ee
// author: Giovanni Marchiori (giovanni.marchiori@cern.ch)
//
// namespace FlatJson: reading of a JSON file containing a single object whose
// values are numbers, strings or arrays of numbers
//
/******************************************************************************/

#include "FlatJson.h"

#include <cctype>
#include <cstdlib>
#include <stdexcept>

namespace
{
  // a recursive-descent parser of the JSON grammar, which keeps only what
  // FlatJson::Value can hold
  class Parser
  {
  public:
    explicit Parser(const std::string& text) : fText(text) {}

    void parseObject(std::map<std::string, FlatJson::Value>& values)
    {
      expect('{');
      if (consume('}'))
        return;
      do
      {
        std::string key = parseString();
        expect(':');
        values[key] = parseValue();
      } while (consume(','));
      expect('}');
      skipSpaces();
      if (fPos != fText.size())
        fail("unexpected text after the end of the object");
    }

  private:
    const std::string& fText;
    size_t fPos = 0;

    [[noreturn]] void fail(const std::string& what) const
    {
      // the line of the error
      int line = 1;
      for (size_t i = 0; i < fPos && i < fText.size(); i++)
        line += (fText[i] == '\n');
      throw std::runtime_error(what + " at line " + std::to_string(line));
    }

    void skipSpaces()
    {
      while (fPos < fText.size() && std::isspace((unsigned char)fText[fPos]))
        fPos++;
    }

    char peek()
    {
      skipSpaces();
      if (fPos >= fText.size())
        fail("unexpected end of the text");
      return fText[fPos];
    }

    bool consume(char c)
    {
      if (peek() != c)
        return false;
      fPos++;
      return true;
    }

    void expect(char c)
    {
      if (!consume(c))
        fail(std::string("expected '") + c + "'");
    }

    std::string parseString()
    {
      expect('"');
      std::string s;
      while (true)
      {
        if (fPos >= fText.size())
          fail("unterminated string");
        char c = fText[fPos++];
        if (c == '"')
          return s;
        if (c != '\\')
        {
          s += c;
          continue;
        }
        if (fPos >= fText.size())
          fail("unterminated string");
        c = fText[fPos++];
        switch (c)
        {
        case 'n': s += '\n'; break;
        case 't': s += '\t'; break;
        case 'r': s += '\r'; break;
        case 'b': s += '\b'; break;
        case 'f': s += '\f'; break;
        case 'u':
          // (not decoded: the strings are not used for the constants)
          if (fPos + 4 > fText.size())
            fail("invalid escape sequence");
          s += "\\u" + fText.substr(fPos, 4);
          fPos += 4;
          break;
        default: s += c; break; // " \ /
        }
      }
    }

    double parseNumber()
    {
      skipSpaces();
      const char* begin = fText.c_str() + fPos;
      char* end = nullptr;
      double x = std::strtod(begin, &end);
      if (end == begin)
        fail("invalid value");
      fPos += end - begin;
      return x;
    }

    bool consumeWord(const std::string& word)
    {
      skipSpaces();
      if (fText.compare(fPos, word.size(), word) != 0)
        return false;
      fPos += word.size();
      return true;
    }

    FlatJson::Value parseValue()
    {
      FlatJson::Value value;
      const char c = peek();
      if (c == '"')
      {
        value.type = FlatJson::Value::Type::String;
        value.string = parseString();
      }
      else if (c == '{')
      {
        // a nested object: parsed and skipped
        expect('{');
        if (!consume('}'))
        {
          do
          {
            parseString();
            expect(':');
            parseValue();
          } while (consume(','));
          expect('}');
        }
      }
      else if (c == '[')
      {
        // an array: kept if it contains only numbers
        expect('[');
        value.type = FlatJson::Value::Type::NumberArray;
        if (!consume(']'))
        {
          do
          {
            FlatJson::Value element = parseValue();
            if (element.type == FlatJson::Value::Type::Number)
              value.numbers.push_back(element.numbers[0]);
            else
              value.type = FlatJson::Value::Type::Other;
          } while (consume(','));
          expect(']');
        }
        if (value.type == FlatJson::Value::Type::Other)
          value.numbers.clear();
      }
      else if (consumeWord("true") || consumeWord("false") || consumeWord("null"))
      {
        // skipped
      }
      else
      {
        value.type = FlatJson::Value::Type::Number;
        value.numbers.push_back(parseNumber());
      }
      return value;
    }
  };
}

bool FlatJson::parse(const std::string& text, std::map<std::string, Value>& values, std::string& error)
{
  try
  {
    Parser(text).parseObject(values);
  }
  catch (const std::exception& e)
  {
    error = e.what();
    return false;
  }
  return true;
}
