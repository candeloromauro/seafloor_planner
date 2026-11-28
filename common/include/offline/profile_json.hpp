#pragma once

#include <QByteArray>
#include <filesystem>
#include <stdexcept>

namespace offline {
// Only .jsonc profiles may contain comments. Blank them rather than deleting
// them, so JSON error offsets and token boundaries still refer to the input.
inline QByteArray profile_json(const std::filesystem::path &path, QByteArray bytes) {
    if (path.extension() != ".jsonc")
        return bytes;

    enum class State { json, string, line_comment, block_comment };
    State state = State::json;
    for (qsizetype i = 0; i < bytes.size(); ++i) {
        const char ch = bytes.at(i);
        const char next = i + 1 < bytes.size() ? bytes.at(i + 1) : '\0';
        switch (state) {
        case State::json:
            if (ch == '"') {
                state = State::string;
            } else if (ch == '/' && (next == '/' || next == '*')) {
                state = next == '/' ? State::line_comment : State::block_comment;
                bytes[i] = ' ';
                bytes[++i] = ' ';
            }
            break;
        case State::string:
            if (ch == '\\' && i + 1 < bytes.size())
                ++i; // Includes an escaped quote or backslash.
            else if (ch == '"')
                state = State::json;
            break;
        case State::line_comment:
            if (ch == '\n' || ch == '\r')
                state = State::json;
            else
                bytes[i] = ' ';
            break;
        case State::block_comment:
            if (ch == '*' && next == '/') {
                bytes[i] = ' ';
                bytes[++i] = ' ';
                state = State::json;
            } else if (ch != '\n' && ch != '\r') {
                bytes[i] = ' ';
            }
            break;
        }
    }
    if (state == State::block_comment)
        throw std::runtime_error("Unterminated block comment in " + path.string());
    return bytes;
}
} // namespace offline
