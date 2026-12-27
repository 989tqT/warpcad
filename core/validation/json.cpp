#include "core/validation/json.hpp"

#include <charconv>
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace warpcad::validation {
namespace {

class Parser {
public:
    Parser(std::string_view input, const JsonLimits& limits)
        : input_(input), limits_(limits) {}

    JsonValue parse() {
        if (input_.size() > limits_.max_bytes) {
            throw std::runtime_error("json exceeds max_bytes limit");
        }
        skip_ws();
        JsonValue val = parse_value(0);
        skip_ws();
        if (pos_ != input_.size()) {
            throw std::runtime_error("unexpected trailing data after json root");
        }
        return val;
    }

private:
    std::string_view input_;
    JsonLimits limits_;
    std::size_t pos_ = 0;
    std::size_t nodes_ = 0;

    void tick_node() {
        if (++nodes_ > limits_.max_nodes) {
            throw std::runtime_error("json exceeds max_nodes limit");
        }
    }

    void skip_ws() {
        while (pos_ < input_.size()) {
            const char c = input_[pos_];
            if (c == ' ' || c == '\t' || c == '\r' || c == '\n') {
                ++pos_;
            } else {
                break;
            }
        }
    }

    char peek() const {
        if (pos_ >= input_.size()) {
            throw std::runtime_error("unexpected end of json input");
        }
        return input_[pos_];
    }

    JsonValue parse_value(std::size_t depth) {
        tick_node();
        if (depth > limits_.max_depth) {
            throw std::runtime_error("json exceeds max_depth limit");
        }
        const char c = peek();
        if (c == '{') return parse_object(depth + 1);
        if (c == '[') return parse_array(depth + 1);
        if (c == '"') return JsonValue{parse_string()};
        if (c == 't') return parse_literal("true", JsonValue{true});
        if (c == 'f') return parse_literal("false", JsonValue{false});
        if (c == 'n') return parse_literal("null", JsonValue{nullptr});
        if (c == '-' || (c >= '0' && c <= '9')) return JsonValue{parse_number()};
        throw std::runtime_error("invalid json token");
    }

    JsonValue parse_literal(std::string_view lit, JsonValue val) {
        if (input_.substr(pos_, lit.size()) != lit) {
            throw std::runtime_error("invalid json literal");
        }
        pos_ += lit.size();
        return val;
    }

    std::uint32_t parse_hex4() {
        if (pos_ + 4 > input_.size()) {
            throw std::runtime_error("truncated unicode escape");
        }
        std::uint32_t code = 0;
        for (int i = 0; i < 4; ++i) {
            const char ch = input_[pos_++];
            code <<= 4;
            if (ch >= '0' && ch <= '9') {
                code |= static_cast<std::uint32_t>(ch - '0');
            } else if (ch >= 'a' && ch <= 'f') {
                code |= static_cast<std::uint32_t>(ch - 'a' + 10);
            } else if (ch >= 'A' && ch <= 'F') {
                code |= static_cast<std::uint32_t>(ch - 'A' + 10);
            } else {
                throw std::runtime_error("invalid hex digit in unicode escape");
            }
        }
        return code;
    }

    static void append_utf8(std::string& out, std::uint32_t cp) {
        if (cp <= 0x7F) {
            out.push_back(static_cast<char>(cp));
        } else if (cp <= 0x7FF) {
            out.push_back(static_cast<char>(0xC0 | (cp >> 6)));
            out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
        } else if (cp <= 0xFFFF) {
            out.push_back(static_cast<char>(0xE0 | (cp >> 12)));
            out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
            out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
        } else if (cp <= 0x10FFFF) {
            out.push_back(static_cast<char>(0xF0 | (cp >> 18)));
            out.push_back(static_cast<char>(0x80 | ((cp >> 12) & 0x3F)));
            out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
            out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
        } else {
            throw std::runtime_error("invalid unicode code point");
        }
    }

    unsigned char next_cont_byte() {
        if (pos_ >= input_.size()) {
            throw std::runtime_error("truncated utf-8 sequence in json string");
        }
        const unsigned char b = static_cast<unsigned char>(input_[pos_++]);
        if ((b & 0xC0u) != 0x80u) {
            throw std::runtime_error("invalid utf-8 continuation byte in json string");
        }
        return b;
    }

    void read_and_validate_utf8(std::string& out, unsigned char b0) {
        if (b0 < 0x80u) {
            out.push_back(static_cast<char>(b0));
            return;
        }
        if (b0 >= 0xC2u && b0 <= 0xDFu) {
            const unsigned char b1 = next_cont_byte();
            out.push_back(static_cast<char>(b0));
            out.push_back(static_cast<char>(b1));
            return;
        }
        if (b0 >= 0xE0u && b0 <= 0xEFu) {
            const unsigned char b1 = next_cont_byte();
            const unsigned char b2 = next_cont_byte();
            if (b0 == 0xE0u && b1 < 0xA0u) {
                throw std::runtime_error("overlong 3-byte utf-8 sequence");
            }
            if (b0 == 0xEDu && b1 >= 0xA0u) {
                throw std::runtime_error("utf-8 encoded surrogate code point");
            }
            out.push_back(static_cast<char>(b0));
            out.push_back(static_cast<char>(b1));
            out.push_back(static_cast<char>(b2));
            return;
        }
        if (b0 >= 0xF0u && b0 <= 0xF4u) {
            const unsigned char b1 = next_cont_byte();
            const unsigned char b2 = next_cont_byte();
            const unsigned char b3 = next_cont_byte();
            if (b0 == 0xF0u && b1 < 0x90u) {
                throw std::runtime_error("overlong 4-byte utf-8 sequence");
            }
            if (b0 == 0xF4u && b1 > 0x8Fu) {
                throw std::runtime_error("utf-8 code point exceeds U+10FFFF");
            }
            out.push_back(static_cast<char>(b0));
            out.push_back(static_cast<char>(b1));
            out.push_back(static_cast<char>(b2));
            out.push_back(static_cast<char>(b3));
            return;
        }
        throw std::runtime_error("invalid utf-8 lead byte in json string");
    }

    std::string parse_string() {
        if (peek() != '"') {
            throw std::runtime_error("expected opening quote");
        }
        ++pos_;
        std::string out;
        while (pos_ < input_.size()) {
            const unsigned char uc = static_cast<unsigned char>(input_[pos_++]);
            if (uc == '"') {
                return out;
            }
            if (uc < 0x20) {
                throw std::runtime_error("unescaped control character in json string");
            }
            if (uc == '\\') {
                if (pos_ >= input_.size()) {
                    throw std::runtime_error("unterminated escape sequence");
                }
                const char esc = input_[pos_++];
                switch (esc) {
                    case '"': out.push_back('"'); break;
                    case '\\': out.push_back('\\'); break;
                    case '/': out.push_back('/'); break;
                    case 'b': out.push_back('\b'); break;
                    case 'f': out.push_back('\f'); break;
                    case 'n': out.push_back('\n'); break;
                    case 'r': out.push_back('\r'); break;
                    case 't': out.push_back('\t'); break;
                    case 'u': {
                        std::uint32_t cp = parse_hex4();
                        if (cp >= 0xD800 && cp <= 0xDBFF) {
                            if (pos_ + 2 > input_.size() || input_[pos_] != '\\' ||
                                input_[pos_ + 1] != 'u') {
                                throw std::runtime_error("unpaired high surrogate");
                            }
                            pos_ += 2;
                            const std::uint32_t low = parse_hex4();
                            if (low < 0xDC00 || low > 0xDFFF) {
                                throw std::runtime_error("invalid low surrogate");
                            }
                            cp = 0x10000 + (((cp - 0xD800) << 10) | (low - 0xDC00));
                        } else if (cp >= 0xDC00 && cp <= 0xDFFF) {
                            throw std::runtime_error("unexpected low surrogate");
                        }
                        append_utf8(out, cp);
                        break;
                    }
                    default:
                        throw std::runtime_error("invalid escape character");
                }
            } else {
                read_and_validate_utf8(out, uc);
            }
            if (out.size() > limits_.max_string_bytes) {
                throw std::runtime_error("json string exceeds max_string_bytes limit");
            }
        }
        throw std::runtime_error("unterminated json string");
    }

    double parse_number() {
        const std::size_t start = pos_;
        if (pos_ < input_.size() && input_[pos_] == '-') {
            ++pos_;
        }
        if (pos_ >= input_.size()) {
            throw std::runtime_error("invalid json number");
        }
        if (input_[pos_] == '0') {
            ++pos_;
        } else if (input_[pos_] >= '1' && input_[pos_] <= '9') {
            while (pos_ < input_.size() && input_[pos_] >= '0' && input_[pos_] <= '9') {
                ++pos_;
            }
        } else {
            throw std::runtime_error("invalid json number digit");
        }
        if (pos_ < input_.size() && input_[pos_] == '.') {
            ++pos_;
            if (pos_ >= input_.size() || input_[pos_] < '0' || input_[pos_] > '9') {
                throw std::runtime_error("invalid json fraction");
            }
            while (pos_ < input_.size() && input_[pos_] >= '0' && input_[pos_] <= '9') {
                ++pos_;
            }
        }
        if (pos_ < input_.size() && (input_[pos_] == 'e' || input_[pos_] == 'E')) {
            ++pos_;
            if (pos_ < input_.size() && (input_[pos_] == '+' || input_[pos_] == '-')) {
                ++pos_;
            }
            if (pos_ >= input_.size() || input_[pos_] < '0' || input_[pos_] > '9') {
                throw std::runtime_error("invalid json exponent");
            }
            while (pos_ < input_.size() && input_[pos_] >= '0' && input_[pos_] <= '9') {
                ++pos_;
            }
        }

        // locale-independent ieee-754 parse via std::from_chars
        const char* first = input_.data() + start;
        const char* last = input_.data() + pos_;
        double val = 0.0;
        const auto res = std::from_chars(first, last, val, std::chars_format::general);
        if (res.ec != std::errc{} || res.ptr != last || !std::isfinite(val)) {
            throw std::runtime_error("non-finite or out-of-range json number");
        }
        return val;
    }

    JsonValue parse_array(std::size_t depth) {
        if (depth > limits_.max_depth) {
            throw std::runtime_error("json exceeds max_depth limit");
        }
        ++pos_; // skip [
        JsonValue::Array arr;
        skip_ws();
        if (peek() == ']') {
            ++pos_;
            return JsonValue{std::move(arr)};
        }
        while (true) {
            skip_ws();
            arr.push_back(parse_value(depth));
            skip_ws();
            const char c = peek();
            if (c == ',') {
                ++pos_;
                continue;
            }
            if (c == ']') {
                ++pos_;
                return JsonValue{std::move(arr)};
            }
            throw std::runtime_error("expected ',' or ']' in json array");
        }
    }

    JsonValue parse_object(std::size_t depth) {
        if (depth > limits_.max_depth) {
            throw std::runtime_error("json exceeds max_depth limit");
        }
        ++pos_; // skip {
        JsonValue::Object obj;
        skip_ws();
        if (peek() == '}') {
            ++pos_;
            return JsonValue{std::move(obj)};
        }
        while (true) {
            skip_ws();
            std::string key = parse_string();
            skip_ws();
            if (peek() != ':') {
                throw std::runtime_error("expected ':' after object key");
            }
            ++pos_;
            skip_ws();
            JsonValue val = parse_value(depth);
            auto [it, inserted] = obj.emplace(std::move(key), std::move(val));
            if (!inserted) {
                throw std::runtime_error("duplicate key in json object");
            }
            skip_ws();
            const char c = peek();
            if (c == ',') {
                ++pos_;
                continue;
            }
            if (c == '}') {
                ++pos_;
                return JsonValue{std::move(obj)};
            }
            throw std::runtime_error("expected ',' or '}' in json object");
        }
    }
};

} // namespace

JsonParseResult parse_json(std::string_view input, const JsonLimits& limits) {
    try {
        Parser p(input, limits);
        return {true, p.parse(), {}};
    } catch (const std::exception& e) {
        return {false, {}, e.what()};
    }
}

} // namespace warpcad::validation
