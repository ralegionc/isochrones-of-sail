# Isochrones of Sail

In the 1840s, a sailing ship from the Netherlands needed about 98 days to reach Java. The captain knew the usual winds from experience, but had no forecast and no radio. **How much faster could the trip have been?**

I sailed 756 real voyages again in the computer, in the winds of those very days. **With good wind maps, captains could have saved about 16 days on the way out.**

![Everywhere a ship could be after each day](figures/hero_isochrones.png)

## How do you know the wind of 1840?

There were already barometers on land and on ships back then. Scientists took those readings of air pressure and calculated the weather that fits them best, all over the world. This is called a **reanalysis**.

The ships' logbooks still exist too. The captain wrote down the position every noon.

## How the computer finds the best route

Racing sailors use **isochrones**, which means "lines of equal time":

1. From the start, work out everywhere the ship could be after six hours, for every possible direction.
2. From each of those places, do it again.
3. Keep going. You get a ring that grows across the ocean.
4. When it touches the harbour, you follow the path backwards. That's the fastest route.

It's closely related to the method a navigation app uses, only that here the "roads" change with the wind.

For this you need to know how fast a ship goes in which wind. I worked that out from the logbooks themselves.

## Three ships race

For each voyage I compare:

- the **real** ship,
- a ship with **good maps** of the average wind in each month, but no forecast,
- a ship with a **crystal ball** that knows all the coming weather.

## What I found

**The real ships took about 15% longer** than the one with good maps.

**The crystal ball hardly helped:** just 1% to 3% more. It was mostly about the right *route*, not about knowing the weather. But the old weather data is blurry, so in reality it might have been more.

**Captains got a little better.** After 1850 they were somewhat closer to the best route. Printed wind charts appeared around 1848. That fits, but it doesn't prove anything.

## The check that failed

Sailors back then knew a classic route: far to the west across the Atlantic. A good model should find it on its own. **My main model didn't.** A second one, in which ships sail better against the wind, did. But I only built it after the first had failed, so I treat it as extra.

Luckily, both give nearly the same answer: 14% and 16%.

## Try it yourself

```bash
git clone https://github.com/ralegionc/isochrones-of-sail
cd isochrones-of-sail
pip install -r requirements.txt
python -m http.server 8000 --directory docs
```

Then open http://localhost:8000 to explore the voyages. To calculate everything yourself, use `python src/run_all.py`. The wind data takes about an hour to download, and each model another 10 to 15 minutes.

## What it can't tell you

- **The computer doesn't know fear.** A real captain avoids ice and storms. I forbade the model to sail too far south, but it still takes risks.
- **Ships had other reasons too,** such as stopping for water or waiting for orders.

## Finding your way around the code

| File | What it does |
|---|---|
| `src/voyages.py` | Reads the logbooks |
| `src/polar.py` | How fast a ship goes in which wind |
| `src/router.py` | Finds the fastest route |
| `src/route_legs.py` | Sails all the voyages |
| `src/stats.py` | Compares the three ships |

Start with `router.py`.

## Want the details?

The [technical write-up](docs/TECHNICAL.md) has all six models, my predictions and what ocean currents change.
