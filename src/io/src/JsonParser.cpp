#include "JsonParser.hpp"
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace cfd {
JsonParser::JsonParser(std::string source) : source_(std::move(source)) {}
void JsonParser::whitespace() {
    while (position_ < source_.size() && std::isspace(static_cast<unsigned char>(source_[position_]))) ++position_;
}
char JsonParser::peek() {
    whitespace();
    return position_ < source_.size() ? source_[position_] : '\0';
}
bool JsonParser::take(char expected) {
    if (peek() != expected) return false;
    ++position_;
    return true;
}
void JsonParser::require(char expected) {
    if (!take(expected)) throw std::invalid_argument("malformed JSON at position " + std::to_string(position_));
}
std::string JsonParser::quoted() {
    require('"');
    std::string result;
    while (position_ < source_.size() && source_[position_] != '"') {
        const char next = source_[position_++];
        if (next != '\\') { result += next; continue; }
        if (position_ >= source_.size()) throw std::invalid_argument("incomplete JSON escape");
        const char escape = source_[position_++];
        if (escape == 'n') { result += '\n'; continue; }
        if (escape == 't') { result += '\t'; continue; }
        if (escape == 'r') { result += '\r'; continue; }
        if (escape == '"' || escape == '\\' || escape == '/') { result += escape; continue; }
        throw std::invalid_argument("unsupported JSON escape");
    }
    require('"');
    return result;
}
JsonValue JsonParser::stringValue() {
    JsonValue result;
    result.isString = true;
    result.text = quoted();
    return result;
}
JsonValue JsonParser::scalar() {
    JsonValue result;
    while (position_ < source_.size()) {
        const char character = source_[position_];
        if (character == ',' || character == '}' || character == ']' || std::isspace(static_cast<unsigned char>(character))) break;
        result.text += character;
        ++position_;
    }
    if (result.text.empty()) throw std::invalid_argument("invalid JSON scalar");
    return result;
}
JsonValue JsonParser::object() {
    require('{');
    JsonValue result;
    result.isObject = true;
    if (take('}')) return result;
    while (true) {
        const std::string key = quoted();
        require(':');
        result.object.emplace(key, value());
        if (take('}')) return result;
        require(',');
    }
}
JsonValue JsonParser::array() {
    require('[');
    JsonValue result;
    result.isArray = true;
    if (take(']')) return result;
    while (true) {
        result.array.push_back(value());
        if (take(']')) return result;
        require(',');
    }
}
JsonValue JsonParser::value() {
    if (peek() == '{') return object();
    if (peek() == '[') return array();
    if (peek() == '"') return stringValue();
    return scalar();
}
JsonValue JsonParser::parse() {
    JsonValue result = value();
    if (peek() != '\0') throw std::invalid_argument("trailing JSON input");
    return result;
}
const JsonValue* JsonParser::find(const JsonValue& value, const std::string& path) {
    const auto separator = path.find('.');
    const std::string key = path.substr(0, separator);
    const auto found = value.object.find(key);
    if (found == value.object.end()) return nullptr;
    if (separator == std::string::npos) return &found->second;
    return find(found->second, path.substr(separator + 1));
}
double JsonParser::number(const JsonValue* value, double fallback) {
    if (!value) return fallback;
    if (value->isArray || value->isObject || value->isString) throw std::invalid_argument("expected JSON number");
    std::size_t consumed = 0;
    const double result = std::stod(value->text, &consumed);
    if (consumed != value->text.size() || !std::isfinite(result)) throw std::invalid_argument("invalid JSON number");
    return result;
}
std::string JsonParser::string(const JsonValue* value, const std::string& fallback) {
    if (!value) return fallback;
    if (!value->isString) throw std::invalid_argument("expected JSON string");
    return value->text;
}
}
