// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

namespace ICARION::fieldsolver::defaults {

inline constexpr double tolerance = 1e-6;
inline constexpr int max_iterations = 20000;
inline constexpr double relaxation = 1.8;
inline constexpr const char* preconditioner = "jacobi";
inline constexpr int r_nodes = 33;
inline constexpr int z_nodes = 65;

} // namespace ICARION::fieldsolver::defaults
