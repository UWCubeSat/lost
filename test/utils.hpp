#ifndef TEST_UTILS_H
#define TEST_UTILS_H

#include "databases.hpp"
#include <string>

namespace lost {

/// simple O(n^2) check
bool AreStarIdentifiersEquivalent(const StarIdentifiers &, const StarIdentifiers &);

}
// silently runs a command in terminal
// upon failure, returns error message and runs command verbose
// otherwise returns "0"
std::string RunTestCMD(std::string cmd);

// returns int parsed from the text after targ in src
int ParseIntAfter(std::string src, const char* targ, int targLen);


#endif
