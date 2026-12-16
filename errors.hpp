#pragma once
#include <expected>
#include <string>

enum class ErrorCode { IO, Header, Record, Input, Internal };

struct Error {
    ErrorCode code;
    std::string message;
};

template <typename T = void> using Result = std::expected<T, Error>;

inline std::unexpected<Error> make_error(ErrorCode code,
                                         const std::string &message) {
    return std::unexpected(Error{code, std::move(message)});
}
