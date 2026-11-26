import pytest

NET = ("<NUMBER OF ZONES> 2\n<NUMBER OF NODES> 3\n<FIRST THRU NODE> 1\n<NUMBER OF LINKS> 3\n<END OF METADATA>\n\n"
       "~ init term cap len fft b power speed toll type ;\n"
       "1 2 100 1 15 0.0333333333333 1 0 0 1 ;\n1 3 100 1 5 0.1 1 0 0 1 ;\n3 2 100 1 5 0.1 1 0 0 1 ;\n")
TRIPS = ("<NUMBER OF ZONES> 2\n<TOTAL OD FLOW> 1000\n<END OF METADATA>\n\n"
         "Origin 1\n    1 :  0.0;    2 : 1000.0;\nOrigin 2\n    1 :  0.0;    2 :  0.0;\n")
SCHEMES = "scheme,init_node,term_node,capacity_multiplier\nwider,1,3,2\nwider,3,2,2\nnarrower,1,2,0.5\n"


@pytest.fixture
def files(tmp_path):
    """A small TNTP network, its trips and two schemes, as net.tntp, trips.tntp and schemes.csv in a folder."""
    for name, text in (("net.tntp", NET), ("trips.tntp", TRIPS), ("schemes.csv", SCHEMES)):
        (tmp_path / name).write_text(text)
    return tmp_path
