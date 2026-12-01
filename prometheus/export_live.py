import argparse
import prometheus_client
import time

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--track", default="singapore", help="driven lap location, e.g. singapore, suzuka")
parser.add_argument("--speed", default="1", help="playback multiplier")
args = parser.parse_args()

slug = args.track.lower()
speed = float(args.speed)

# start prometheus client server
prometheus_client.start_http_server(8000)

# create gauge for each, and track label
distance_m = prometheus_client.Gauge('distance_m', 'distance gauge')
speed_ms = prometheus_client.Gauge('speed_ms', 'speed gauge')
lon_acc_ms2 = prometheus_client.Gauge('lon_acc_ms2', 'longitudinal acceleration gauge')
lat_acc_ms2 = prometheus_client.Gauge('lat_acc_ms2', 'lateral acceleration gauge')
grip_usage = prometheus_client.Gauge('grip_usage', 'grip usage gauge')
# track = distance_m.labels(slug=slug)

# loop over csv rows, set gauges, sleep (t[i+1]-t[i])/speed
t = []
distances = []
speeds = []
lon_accs = []
lat_accs = []
grips = []

with open(f'data/{slug}_lap_telemetry.csv') as infile:
    for line in infile:
        if not line.startswith('time_s'):
            nums = line.split(',')
            t.append(float(nums[0]))
            distances.append(float(nums[1]))
            speeds.append(float(nums[2]))
            lon_accs.append(float(nums[3]))
            lat_accs.append(float(nums[4]))
            grips.append(float(nums[5]))


    for i in range(len(t)-1):
        if not line.startswith('time_s'):
            distance_m.set(distances[i])
            speed_ms.set(speeds[i])
            lon_acc_ms2.set(lon_accs[i])
            lat_acc_ms2.set(lat_accs[i])
            grip_usage.set(grips[i])
            time.sleep((t[i+1]-t[i])/speed)
