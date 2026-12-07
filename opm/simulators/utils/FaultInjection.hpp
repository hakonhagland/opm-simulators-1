/*
  Copyright 2026 Equinor ASA.

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
*/

// PROTOTYPE: fault injection for testing the parallel failure paths.
//
// The environment variable OPM_FAULT_INJECT selects one site at which one
// rank, or every rank, throws:
//
//   OPM_FAULT_INJECT=<site>:<rank|all>[:<hit>[:<type>]]
//   OPM_FAULT_INJECT=list
//
// <site>  a site name as printed by "list", e.g. BlackoilWellModel_impl.hpp:401
// <rank>  a rank of MPI_COMM_WORLD, or "all"
// <hit>   throw the hit-th time the site is reached on that rank (default 1)
// <type>  logic (default, std::logic_error: ends the run),
//         runtime (std::runtime_error: the time stepper cuts the step),
//         numerical (Opm::NumericalProblem: likewise)
//
// "list" prints, at the end of the run, every site each rank reached and how
// often, one line per site: "FAULT-SITE rank <r> <site> <count>".
//
// A site is placed with OPM_FAULT_POINT(); every parallel try-catch region
// has one at the start of its body.

#ifndef OPM_FAULT_INJECTION_HPP
#define OPM_FAULT_INJECTION_HPP

#include <opm/common/Exceptions.hpp>

#if HAVE_MPI
#include <mpi.h>
#endif

#include <cstdlib>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace Opm::FaultInjection {

struct Spec
{
    bool active = false;
    bool list = false;
    std::string site;
    bool all_ranks = false;
    int rank = -1;
    int hit = 1;
    std::string type = "logic";
};

inline int worldRank()
{
#if HAVE_MPI
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (initialized) {
        int rank = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        return rank;
    }
#endif
    return 0;
}

// The rank, remembered at the first site: the list is printed at exit,
// after MPI_Finalize(), when MPI may no longer be asked.
inline int& cachedRank()
{
    static int rank = -1;
    return rank;
}

inline std::map<std::string, int>& counts()
{
    // Never freed: printSites() runs at exit, after the destructors of
    // function-local statics constructed later than its registration.
    static auto* c = new std::map<std::string, int>;
    return *c;
}

inline void printSites()
{
    std::ostringstream out;
    const int rank = cachedRank();
    for (const auto& [site, n] : counts()) {
        out << "FAULT-SITE rank " << rank << ' ' << site << ' ' << n << '\n';
    }
    std::cerr << out.str() << std::flush;
}

inline Spec parseSpec()
{
    Spec s;
    const char* env = std::getenv("OPM_FAULT_INJECT");
    if (env == nullptr || *env == '\0') {
        return s;
    }
    const std::string text{env};
    if (text == "list") {
        s.list = true;
        std::atexit(&printSites);
        return s;
    }
    // The site name itself contains a ':' (file:line), so split from the left
    // in fields "file:line", rank, hit, type.
    std::vector<std::string> f;
    std::size_t pos = 0;
    while (true) {
        const auto p = text.find(':', pos);
        f.push_back(text.substr(pos, p == std::string::npos ? p : p - pos));
        if (p == std::string::npos) {
            break;
        }
        pos = p + 1;
    }
    if (f.size() < 3) {
        std::cerr << "OPM_FAULT_INJECT: cannot parse '" << text << "'\n";
        return s;
    }
    s.site = f[0] + ":" + f[1];
    if (f[2] == "all") {
        s.all_ranks = true;
    } else {
        s.rank = std::stoi(f[2]);
    }
    if (f.size() > 3) {
        s.hit = std::stoi(f[3]);
    }
    if (f.size() > 4) {
        s.type = f[4];
    }
    s.active = true;
    return s;
}

inline const Spec& spec()
{
    static const Spec s = parseSpec();
    return s;
}

inline std::string siteName(const char* file, const int line)
{
    std::string f{file};
    const auto slash = f.find_last_of('/');
    if (slash != std::string::npos) {
        f = f.substr(slash + 1);
    }
    return f + ":" + std::to_string(line);
}

inline void reachedSite(const std::string& site);

inline void reached(const char* file, const int line)
{
    const Spec& s = spec();
    if (!s.active && !s.list) {
        return;
    }
    reachedSite(siteName(file, line));
}

// A site in a loop over the wells of this rank: the site name carries the
// well name, "file:line@WELL". Only the ranks that own the well reach it, so
// "<site>@WELL:all" throws on the owners of WELL only.
inline void reachedWell(const char* file, const int line, const std::string& well)
{
    const Spec& s = spec();
    if (!s.active && !s.list) {
        return;
    }
    reachedSite(siteName(file, line) + "@" + well);
}

inline void reachedSite(const std::string& site)
{
    const Spec& s = spec();
    if (cachedRank() < 0) {
        cachedRank() = worldRank();
    }
    const int n = ++counts()[site];
    if (!s.active || site != s.site || n != s.hit) {
        return;
    }
    const int rank = cachedRank();
    if (!s.all_ranks && rank != s.rank) {
        return;
    }
    std::ostringstream msg;
    msg << "FAULT-INJECT: " << s.type << " throw at " << site
        << " on rank " << rank << " (hit " << n << ")";
    std::cerr << msg.str() + "\n" << std::flush;
    if (s.type == "runtime") {
        throw std::runtime_error(msg.str());
    }
    if (s.type == "numerical") {
        throw NumericalProblem(msg.str());
    }
    throw std::logic_error(msg.str());
}

} // namespace Opm::FaultInjection

#define OPM_FAULT_POINT() ::Opm::FaultInjection::reached(__FILE__, __LINE__)
#define OPM_FAULT_POINT_WELL(well_name) \
    ::Opm::FaultInjection::reachedWell(__FILE__, __LINE__, (well_name))

#endif // OPM_FAULT_INJECTION_HPP
