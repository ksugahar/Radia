import re

from radia.stream_function import RegularizedTSVD

from radia_mcp.streamfunction import coil_design
from radia_mcp.streamfunction.knowledge.aca_tsvd import get_aca_tsvd_knowledge


def test_manufacturable_winding_lessons_reference_live_api():
    knowledge = get_aca_tsvd_knowledge("single_stroke")
    heading = "## Design lessons for manufacturable windings"
    assert heading in knowledge
    lessons = knowledge.split(heading, 1)[1].split("\n## ", 1)[0]
    rows = re.findall(r"^\| ([1-7])\. [^|]+ \| ([^|]+) \| ([^|]+) \|$", lessons, re.M)
    assert [int(number) for number, _, _ in rows] == list(range(1, 8))

    owners = {
        "coil_design": coil_design,
        "radia.stream_function.RegularizedTSVD": RegularizedTSVD,
    }
    for number, owner, functions in rows:
        if number == "4":
            assert owner == "not implemented"
            assert not re.findall(r"`([^`]+)`", functions)
            continue
        names = re.findall(r"`([^`]+)`", functions)
        assert names
        for name in names:
            assert callable(getattr(owners[owner], name, None)), f"{owner}.{name}"
