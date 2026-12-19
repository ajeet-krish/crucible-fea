#pragma once
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// ==========================================================================
// JSON DOM -- small self-contained parser/writer (no external dependency)
// Preserves object key insertion order so dumps are stable.
// ==========================================================================

namespace json {

class ParseError : public std::runtime_error {
public:
    size_t line = 1;
    size_t column = 1;
    ParseError(const std::string& msg, size_t ln, size_t col)
        : std::runtime_error(msg + " at line " + std::to_string(ln) +
                             ", column " + std::to_string(col)),
          line(ln), column(col) {}
};

class TypeError : public std::runtime_error {
public:
    explicit TypeError(const std::string& msg) : std::runtime_error(msg) {}
};

struct Value {
    enum class Type { Null, Bool, Number, String, Array, Object };

    Type type = Type::Null;
    bool bool_val = false;
    double num_val = 0.0;
    std::string str_val;
    std::vector<Value> arr_val;
    std::vector<std::pair<std::string, Value>> obj_val;

    Value() = default;
    static Value null() { return Value(); }
    static Value boolean(bool b) { Value v; v.type = Type::Bool; v.bool_val = b; return v; }
    static Value number(double x) { Value v; v.type = Type::Number; v.num_val = x; return v; }
    static Value string(std::string s) {
        Value v; v.type = Type::String; v.str_val = std::move(s); return v;
    }
    static Value array() { Value v; v.type = Type::Array; return v; }
    static Value object() { Value v; v.type = Type::Object; return v; }

    bool is_null() const { return type == Type::Null; }
    bool is_bool() const { return type == Type::Bool; }
    bool is_number() const { return type == Type::Number; }
    bool is_string() const { return type == Type::String; }
    bool is_array() const { return type == Type::Array; }
    bool is_object() const { return type == Type::Object; }

    bool as_bool() const {
        if (type != Type::Bool) throw TypeError("JSON value is not a boolean");
        return bool_val;
    }
    double as_double() const {
        if (type != Type::Number) throw TypeError("JSON value is not a number");
        return num_val;
    }
    long long as_int() const {
        if (type != Type::Number) throw TypeError("JSON value is not a number");
        if (std::floor(num_val) != num_val)
            throw TypeError("JSON number is not an integer");
        return static_cast<long long>(num_val);
    }
    const std::string& as_string() const {
        if (type != Type::String) throw TypeError("JSON value is not a string");
        return str_val;
    }

    const std::vector<Value>& items() const {
        if (type != Type::Array) throw TypeError("JSON value is not an array");
        return arr_val;
    }
    std::vector<Value>& items() {
        if (type != Type::Array) throw TypeError("JSON value is not an array");
        return arr_val;
    }

    bool contains(const std::string& key) const {
        if (type != Type::Object) return false;
        for (const auto& kv : obj_val)
            if (kv.first == key) return true;
        return false;
    }
    const Value* find(const std::string& key) const {
        if (type != Type::Object) return nullptr;
        for (const auto& kv : obj_val)
            if (kv.first == key) return &kv.second;
        return nullptr;
    }
    Value* find(const std::string& key) {
        if (type != Type::Object) return nullptr;
        for (auto& kv : obj_val)
            if (kv.first == key) return &kv.second;
        return nullptr;
    }
    const Value& at(const std::string& key) const {
        const Value* v = find(key);
        if (!v) throw TypeError("missing key: " + key);
        return *v;
    }
    Value& operator[](const std::string& key) {
        if (type != Type::Object) throw TypeError("JSON value is not an object");
        for (auto& kv : obj_val)
            if (kv.first == key) return kv.second;
        obj_val.emplace_back(key, Value());
        return obj_val.back().second;
    }
    void set(const std::string& key, Value v) {
        if (type != Type::Object) throw TypeError("JSON value is not an object");
        for (auto& kv : obj_val) {
            if (kv.first == key) { kv.second = std::move(v); return; }
        }
        obj_val.emplace_back(key, std::move(v));
    }
    void push(Value v) {
        if (type != Type::Array) throw TypeError("JSON value is not an array");
        arr_val.push_back(std::move(v));
    }
    size_t size() const {
        if (type == Type::Array) return arr_val.size();
        if (type == Type::Object) return obj_val.size();
        return 0;
    }

    // ---------------- serialization ----------------
    static void escape_into(const std::string& s, std::string& out) {
        out.push_back('"');
        for (unsigned char c : s) {
            switch (c) {
                case '"': out += "\\\""; break;
                case '\\': out += "\\\\"; break;
                case '\b': out += "\\b"; break;
                case '\f': out += "\\f"; break;
                case '\n': out += "\\n"; break;
                case '\r': out += "\\r"; break;
                case '\t': out += "\\t"; break;
                default:
                    if (c < 0x20) {
                        char buf[8];
                        std::snprintf(buf, sizeof(buf), "\\u%04x", static_cast<unsigned>(c));
                        out += buf;
                    } else {
                        out.push_back(static_cast<char>(c));
                    }
            }
        }
        out.push_back('"');
    }

    static std::string format_number(double x) {
        if (!std::isfinite(x)) return "null";
        if (std::floor(x) == x && std::abs(x) < 9e15) {
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%lld", static_cast<long long>(x));
            return buf;
        }
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.15g", x);
        return buf;
    }

    void dump_into(std::string& out, bool pretty, int depth) const {
        auto newline_indent = [&](int d) {
            if (!pretty) return;
            out.push_back('\n');
            out.append(static_cast<size_t>(d) * 2, ' ');
        };
        switch (type) {
            case Type::Null: out += "null"; break;
            case Type::Bool: out += bool_val ? "true" : "false"; break;
            case Type::Number: out += format_number(num_val); break;
            case Type::String: escape_into(str_val, out); break;
            case Type::Array: {
                out.push_back('[');
                for (size_t i = 0; i < arr_val.size(); ++i) {
                    if (i > 0) out.push_back(',');
                    newline_indent(depth + 1);
                    arr_val[i].dump_into(out, pretty, depth + 1);
                }
                if (!arr_val.empty()) newline_indent(depth);
                out.push_back(']');
                break;
            }
            case Type::Object: {
                out.push_back('{');
                for (size_t i = 0; i < obj_val.size(); ++i) {
                    if (i > 0) out.push_back(',');
                    newline_indent(depth + 1);
                    escape_into(obj_val[i].first, out);
                    out.push_back(':');
                    if (pretty) out.push_back(' ');
                    obj_val[i].second.dump_into(out, pretty, depth + 1);
                }
                if (!obj_val.empty()) newline_indent(depth);
                out.push_back('}');
                break;
            }
        }
    }

    std::string dump(bool pretty = false) const {
        std::string out;
        out.reserve(256);
        dump_into(out, pretty, 0);
        return out;
    }

    // ---------------- parsing ----------------
    struct Parser {
        const std::string& s;
        size_t i = 0;

        explicit Parser(const std::string& text) : s(text) {}

        [[noreturn]] void fail(const std::string& msg) const {
            size_t line = 1, col = 1;
            for (size_t k = 0; k < i && k < s.size(); ++k) {
                if (s[k] == '\n') { ++line; col = 1; } else { ++col; }
            }
            throw ParseError(msg, line, col);
        }
        void ws() {
            while (i < s.size() && (s[i] == ' ' || s[i] == '\t' ||
                                    s[i] == '\n' || s[i] == '\r')) ++i;
        }
        char peek() { ws(); return i < s.size() ? s[i] : '\0'; }

        static void append_utf8(std::string& out, uint32_t cp) {
            if (cp <= 0x7F) out.push_back(static_cast<char>(cp));
            else if (cp <= 0x7FF) {
                out.push_back(static_cast<char>(0xC0 | (cp >> 6)));
                out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
            } else if (cp <= 0xFFFF) {
                out.push_back(static_cast<char>(0xE0 | (cp >> 12)));
                out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
                out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
            } else {
                out.push_back(static_cast<char>(0xF0 | (cp >> 18)));
                out.push_back(static_cast<char>(0x80 | ((cp >> 12) & 0x3F)));
                out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
                out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
            }
        }
        uint32_t parse_hex4() {
            if (i + 4 > s.size()) fail("incomplete \\u escape");
            uint32_t v = 0;
            for (int k = 0; k < 4; ++k) {
                char c = s[i++];
                v <<= 4;
                if (c >= '0' && c <= '9') v |= static_cast<uint32_t>(c - '0');
                else if (c >= 'a' && c <= 'f') v |= static_cast<uint32_t>(c - 'a' + 10);
                else if (c >= 'A' && c <= 'F') v |= static_cast<uint32_t>(c - 'A' + 10);
                else fail("invalid \\u escape");
            }
            return v;
        }
        std::string parse_string() {
            if (i >= s.size() || s[i] != '"') fail("expected string");
            ++i;
            std::string out;
            while (i < s.size()) {
                char c = s[i++];
                if (c == '"') return out;
                if (c == '\\') {
                    if (i >= s.size()) fail("unterminated escape");
                    char e = s[i++];
                    switch (e) {
                        case '"': out.push_back('"'); break;
                        case '\\': out.push_back('\\'); break;
                        case '/': out.push_back('/'); break;
                        case 'b': out.push_back('\b'); break;
                        case 'f': out.push_back('\f'); break;
                        case 'n': out.push_back('\n'); break;
                        case 'r': out.push_back('\r'); break;
                        case 't': out.push_back('\t'); break;
                        case 'u': {
                            uint32_t cp = parse_hex4();
                            if (cp >= 0xD800 && cp <= 0xDBFF) {
                                if (i + 1 < s.size() && s[i] == '\\' && s[i + 1] == 'u') {
                                    i += 2;
                                    uint32_t lo = parse_hex4();
                                    if (lo >= 0xDC00 && lo <= 0xDFFF) {
                                        cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                                    } else {
                                        fail("invalid surrogate pair");
                                    }
                                } else {
                                    fail("missing low surrogate");
                                }
                            }
                            append_utf8(out, cp);
                            break;
                        }
                        default: fail("invalid escape");
                    }
                } else if (static_cast<unsigned char>(c) < 0x20) {
                    fail("control character in string");
                } else {
                    out.push_back(c);
                }
            }
            fail("unterminated string");
        }
        double parse_number() {
            size_t start = i;
            if (i < s.size() && s[i] == '-') ++i;
            if (i >= s.size() || s[i] < '0' || s[i] > '9') fail("invalid number");
            if (s[i] == '0') {
                ++i;
            } else {
                while (i < s.size() && s[i] >= '0' && s[i] <= '9') ++i;
            }
            if (i < s.size() && s[i] == '.') {
                ++i;
                if (i >= s.size() || s[i] < '0' || s[i] > '9') fail("invalid number fraction");
                while (i < s.size() && s[i] >= '0' && s[i] <= '9') ++i;
            }
            if (i < s.size() && (s[i] == 'e' || s[i] == 'E')) {
                ++i;
                if (i < s.size() && (s[i] == '+' || s[i] == '-')) ++i;
                if (i >= s.size() || s[i] < '0' || s[i] > '9') fail("invalid number exponent");
                while (i < s.size() && s[i] >= '0' && s[i] <= '9') ++i;
            }
            const std::string token = s.substr(start, i - start);
            try {
                return std::stod(token);
            } catch (...) {
                fail("number out of range");
            }
        }
        Value parse_value(int depth) {
            if (depth > 64) fail("nesting too deep");
            ws();
            if (i >= s.size()) fail("unexpected end of input");
            char c = s[i];
            if (c == 'n') {
                if (s.compare(i, 4, "null") == 0) { i += 4; return Value::null(); }
                fail("invalid literal");
            }
            if (c == 't') {
                if (s.compare(i, 4, "true") == 0) { i += 4; return Value::boolean(true); }
                fail("invalid literal");
            }
            if (c == 'f') {
                if (s.compare(i, 5, "false") == 0) { i += 5; return Value::boolean(false); }
                fail("invalid literal");
            }
            if (c == '"') return Value::string(parse_string());
            if (c == '[') {
                ++i;
                Value arr = Value::array();
                ws();
                if (i < s.size() && s[i] == ']') { ++i; return arr; }
                while (true) {
                    arr.arr_val.push_back(parse_value(depth + 1));
                    ws();
                    if (i < s.size() && s[i] == ',') { ++i; continue; }
                    if (i < s.size() && s[i] == ']') { ++i; break; }
                    fail("expected ',' or ']' in array");
                }
                return arr;
            }
            if (c == '{') {
                ++i;
                Value obj = Value::object();
                ws();
                if (i < s.size() && s[i] == '}') { ++i; return obj; }
                while (true) {
                    ws();
                    if (i >= s.size() || s[i] != '"') fail("expected object key");
                    std::string key = parse_string();
                    ws();
                    if (i >= s.size() || s[i] != ':') fail("expected ':' after key");
                    ++i;
                    Value val = parse_value(depth + 1);
                    obj.set(key, std::move(val));
                    ws();
                    if (i < s.size() && s[i] == ',') { ++i; continue; }
                    if (i < s.size() && s[i] == '}') { ++i; break; }
                    fail("expected ',' or '}' in object");
                }
                return obj;
            }
            if (c == '-' || (c >= '0' && c <= '9')) {
                return Value::number(parse_number());
            }
            fail("unexpected character");
        }
        Value parse_document() {
            Value v = parse_value(0);
            ws();
            if (i != s.size()) fail("trailing characters after JSON value");
            return v;
        }
    };

    static Value parse(const std::string& text) {
        Parser p(text);
        return p.parse_document();
    }

    static Value parse_file(const std::string& path) {
        constexpr long long MAX_JSON_FILE_BYTES = 512LL * 1024LL * 1024LL;
        std::ifstream f(path, std::ios::binary);
        if (!f.is_open()) throw std::runtime_error("cannot open JSON file: " + path);
        f.seekg(0, std::ios::end);
        const long long size = static_cast<long long>(f.tellg());
        if (size > MAX_JSON_FILE_BYTES) {
            throw std::runtime_error("JSON file exceeds 512 MB safety limit: " + path);
        }
        f.seekg(0, std::ios::beg);
        std::ostringstream ss;
        ss << f.rdbuf();
        return parse(ss.str());
    }
};

}  // namespace json
