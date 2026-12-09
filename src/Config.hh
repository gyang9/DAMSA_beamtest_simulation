#ifndef CONFIG_HH
#define CONFIG_HH

#include "globals.hh"
#include <cstdlib>
#include <string>

// The run options are environment variables. They are listed in the README.

namespace config {

// true if the variable is set to 1
inline bool Flag(const char* name)
{
    const char* s = std::getenv(name);
    return s && std::string(s) == "1";
}

inline double Number(const char* name, double def)
{
    const char* s = std::getenv(name);
    return s ? std::atof(s) : def;
}

inline int Integer(const char* name, int def)
{
    const char* s = std::getenv(name);
    return s ? std::atoi(s) : def;
}

inline std::string Text(const char* name)
{
    const char* s = std::getenv(name);
    return s ? s : "";
}

// LIBRARY_MODE selects the detector for which the photon library is made
enum class Library { none, liquid, paddle };

inline Library LibraryMode()
{
    const std::string s = Text("LIBRARY_MODE");
    if (s.empty()) return Library::none;
    if (s == "LQ") return Library::liquid;
    if (s == "P1") return Library::paddle;
    G4Exception("config::LibraryMode", "Config001", FatalException,
                "LIBRARY_MODE has to be LQ or P1");
    return Library::none;
}

}

#endif
