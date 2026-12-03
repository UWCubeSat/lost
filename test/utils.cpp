#include "utils.hpp"

#include <algorithm>
#include <vector>

#include "databases.hpp"

namespace lost {

bool AreStarIdentifiersEquivalent(const StarIdentifiers &ids1, const StarIdentifiers &ids2) {
    if (ids1.size() != ids2.size()) {
        return false;
    }

    for (const StarIdentifier &id1 : ids1) {
        if (std::find(ids2.cbegin(), ids2.cend(), id1) == ids2.cend()) {
            return false;
        }
    }
    return true;
}


}

std::string RunTestCMD(std::string cmd)
{
    int success = std::system((cmd + " > /dev/null 2>&1").c_str());

    if(success != 0)
    {
        std::system(cmd.c_str());
        return std::string("command failed, code " + std::to_string(success) + ". Ran verbose: \"" + cmd + "\"");
    }

    return "0";
}

int ParseIntAfter(std::string src, const char* targ, int targLen)
{
    size_t startInd = src.find(targ) + targLen;
    return std::stoi(src.substr(startInd, src.find("\n", startInd) - startInd));
}