#pragma once
#include <cstddef>
#include <map>
#include <string>
#include <vector>

namespace cfd {
struct JsonValue {
    std::map<std::string, JsonValue> object;
    std::vector<JsonValue> array;
    std::string text;
    bool isObject = false;
    bool isArray = false;
    bool isString = false;
};
class JsonParser {
public:
    explicit JsonParser(std::string source);
    JsonValue parse();
    static const JsonValue* find(const JsonValue& value, const std::string& path);
    static double number(const JsonValue* value, double fallback);
    static std::string string(const JsonValue* value, const std::string& fallback);
private:
    JsonValue value();
    JsonValue object();
    JsonValue array();
    JsonValue stringValue();
    JsonValue scalar();
    std::string quoted();
    void whitespace();
    char peek();
    bool take(char expected);
    void require(char expected);
    std::string source_;
    std::size_t position_ = 0;
};
}
