"""Frozen v3 post-processing parameters; no raw-data preprocessing dependencies."""
from types import SimpleNamespace

MARKETS = [
    "Atlanta",
    "Chicago",
    "Columbus",
    "Dallas-Fort Worth",
    "Hillsboro-Portland",
    "Northern Virginia",
    "Phoenix",
    "Silicon Valley",
]
AREAS = (10.0, 25.0, 50.0)
SHAPES = ((1, 0), (1, 45), (2, 0), (2, 45), (2, 90), (3, 0), (3, 45), (3, 90))

PROFILES = {
    "strict": {
        "water": 0.02,
        "wetland": 0.02,
        "slope": 5.0,
        "dense": 0.05,
        "building": 0.005,
        "continuity": 0.90,
    },
    "baseline": {
        "water": 0.05,
        "wetland": 0.05,
        "slope": 10.0,
        "dense": 0.10,
        "building": 0.02,
        "continuity": 0.80,
    },
    "relaxed": {
        "water": 0.10,
        "wetland": 0.10,
        "slope": 15.0,
        "dense": 0.20,
        "building": 0.05,
        "continuity": 0.70,
    },
}

BROWNFIELD = {
    "strict": {**PROFILES["strict"], "dense": 0.50, "building": 0.10, "continuity": 0.80},
    "baseline": {**PROFILES["baseline"], "dense": 0.70, "building": 0.20, "continuity": 0.70},
    "relaxed": {**PROFILES["relaxed"], "dense": 0.90, "building": 0.40, "continuity": 0.60},
}


def slug(value: str) -> str:
    return value.lower().replace(" ", "_").replace("-", "_")


def source_module() -> SimpleNamespace:
    model = SimpleNamespace(MARKETS=[(market, None, None) for market in MARKETS])
    return SimpleNamespace(
        PROFILES=PROFILES,
        BROWNFIELD=BROWNFIELD,
        AREAS=AREAS,
        SHAPES=SHAPES,
        slug=slug,
        module=lambda: model,
    )
