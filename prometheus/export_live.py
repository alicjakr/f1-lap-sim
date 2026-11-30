# parse --track and --speed (def 1)
import argparse
import prometheus_client

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--track", default="singapore", help="driven lap location, e.g. singapore, suzuka")
parser.add_argument("--speed", default="1", help="playback multiplier")
args = parser.parse_args()

slug = args.track.lower()

with open(f'data/{slug}_lap_telemetry.csv') as infile:
    with open(f'prometheus/{slug}_lap_telemetry.prom', 'w') as outfile:
        for line in infile:
            metrics = get_metrics(line.rstrip())
            for metric in metrics:
                outfile.write(metric + '\n')
        outfile.write('# EOF')

# start prometheus client server
prometheus_client.start_http_server(8000)

# create gauge for each, and track lanel
distance_m = prometheus_client.Gague('distance_m')
speed_ms = prometheus_client.Gague('speed_ms')
lon_acc_ms2 = prometheus_client.Gague('lon_acc_ms2')
lat_acc_ms2 = prometheus_client.Gague('lat_acc_ms2')
grip_usage = prometheus_client.Gague('grip_usage')
track = prometheus_client.Label('track')

# loop over csv rows, set gauges, sleep (t[i+1]-t[i])/speed
while True:
    with open(f'data/{slug}_lap_telemetry.csv') as infile:
        for line in infile:
            distance_m = line
        process_request()

# loop or stop decision

# prometheus.yml - add job with targetsL ["host.docker.internal:8000"] and scrape_interval: 1s, scrape_timeout

# docker-compose - no changes needed

# grafana now-2m, refresh 1s

# prometheus_clint in requirements.txt