#pragma once
#include <expected>
#include <iostream>
#include <string>
#include <utility>

enum class ErrorCode { IO, Header, Record, Input, Internal };

struct Error {
    ErrorCode code;
    std::string message;
};

template <typename T = void> using Result = std::expected<T, Error>;

inline std::unexpected<Error> make_error(ErrorCode code, std::string message) {
    return std::unexpected(Error{code, std::move(message)});
}

inline Error with_context(Error e, const std::string &context) {
    e.message = context + ": " + e.message;
    return e;
}

inline void report(const Error &e) {
    std::cerr << "ERROR: " << e.message << std::endl;
}

inline void warn(const Error &e) {
    std::cerr << "WARN: " << e.message << std::endl;
}
