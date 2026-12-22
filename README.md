# Pirate Weather Status

The page at [status.pirateweather.net](https://status.pirateweather.net): whether each weather
model, alert feed and API region behind Pirate Weather is current, processing, late or failed, and
whether a problem is with the provider or with Pirate Weather.

- `index.html` is the whole page, with no dependencies. It reads `status.json` and `history.json`,
  which `API/model_status.py` in
  [pirate-weather-code](https://github.com/Pirate-Weather/pirate-weather-code) writes every 5 minutes.
- `models.json` holds each model's area, facts and variables. `build/build_models.py` generates it.
