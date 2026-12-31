#pragma once

#include "psrio/detail/exceptions.hpp"
#include "psrio/detail/finite.hpp"

#include <fmt/format.h>
#include <string_view>

namespace psrio::detail {

/// Header parsers return the sample time a file gives, 0 when it has none.
/// Every reader calls this when it opens, so an open reader has `tsamp() > 0`.
/// @throws FormatError unless @p tsamp is finite and positive.
inline void require_sample_time(double tsamp, std::string_view name) {
    if (!is_finite(tsamp) || tsamp <= 0.0) {
        throw FormatError(fmt::format(
            "psrio: {} has no positive sample time in its header", name));
    }
}

} // namespace psrio::detail
