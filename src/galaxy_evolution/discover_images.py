import json
import re
from concurrent.futures import ThreadPoolExecutor
from html.parser import HTMLParser
from urllib.parse import urlsplit

from .tng_client import ORIGIN, SourceError, official_url

PARTITION_PATH = re.compile(
    r"/api/(TNG50-1|TNG100-1)/files/skirt_images_hsc_(idealized|realistic)_(v[0-3])_(\d+)/$"
)
IMAGE_PATH = re.compile(
    r"/api/(TNG50-1|TNG100-1)/snapshots/(\d+)/subhalos/(\d+)/skirt/"
    r"skirt_images_hsc_(idealized|realistic)_(v[0-3])\.fits$"
)


def image_key(url):
    match = IMAGE_PATH.fullmatch(urlsplit(url).path)
    if not match:
        return None
    sim, snap, subfind, product, view = match.groups()
    return sim, int(snap), int(subfind), product, view


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.hrefs = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "a" and attrs.get("href"):
            self.hrefs.append((attrs["href"], attrs.get("rel", "")))


def strings(value):
    if isinstance(value, str):
        yield value
    elif isinstance(value, list):
        for item in value:
            yield from strings(item)
    elif isinstance(value, dict):
        for item in value.values():
            yield from strings(item)


def load_partition(store, sim, partition):
    url, snap, product, view = partition
    data = store.json(url, f"inventories/{sim}/{product}_{view}_{snap}.json")
    files = data.get("files") if isinstance(data, dict) else None
    if not isinstance(files, list):
        raise SourceError("inventory_partition_unrecognized")
    output = {}
    for link in files:
        source = official_url(link, url)
        key = image_key(source)
        if not key or key[:2] != (sim, snap) or key[3:] != (product, view) or key in output:
            raise SourceError("inventory_partition_identity")
        output[key] = source
    return output


def load_inventory(store, sim, targets=None, workers=2):
    """Accept only inventory links with explicit snapshot, object, product and camera."""
    start = f"{ORIGIN}/api/{sim}/files/skirt_images_hsc/"
    next_url = start
    pages = set()
    inventory = {}
    while next_url:
        if next_url in pages or len(pages) >= 5000:
            raise SourceError("inventory_pagination_invalid")
        pages.add(next_url)
        relative = f"inventories/{sim}/page-{len(pages):04d}.source"
        record = store.fetch(next_url, relative)
        store.require(record)
        raw = (store.root / relative).read_text()
        if raw.lstrip().startswith(("{", "[")):
            value = json.loads(raw)
            if len(pages) == 1 and isinstance(value, list):
                partitions = []
                for link in value:
                    if not isinstance(link, str):
                        continue
                    url = official_url(link, next_url)
                    match = PARTITION_PATH.fullmatch(urlsplit(url).path)
                    if match and match[1] == sim:
                        product, view, snap = match[2], match[3], int(match[4])
                        if (targets is None or (product, view) in targets) and 72 <= snap <= 91:
                            partitions.append((url, snap, product, view))
                if partitions:
                    expected = {(snap, product, view) for snap in range(72, 92)
                                for product, view in (targets or {(p[2], p[3]) for p in partitions})}
                    if {(snap, product, view) for _, snap, product, view in partitions} != expected:
                        raise SourceError("inventory_partitions_incomplete")
                    with ThreadPoolExecutor(max_workers=workers) as pool:
                        for partition_files in pool.map(lambda part: load_partition(store, sim, part), partitions):
                            inventory.update(partition_files)
                    return inventory
            links = strings(value)
            next_link = value.get("next") if isinstance(value, dict) else None
        else:
            parser = Links()
            parser.feed(raw)
            links = (href for href, _ in parser.hrefs)
            next_link = next((href for href, rel in parser.hrefs if "next" in rel.split()), None)
            if "next" in raw.lower() and not next_link and len(parser.hrefs) == 0:
                raise SourceError("inventory_unrecognized")
        page_count = 0
        for link in links:
            if not link.lower().endswith(".fits"):
                continue
            try:
                url = official_url(link, next_url)
            except SourceError:
                continue
            key = image_key(url)
            if key and key[0] == sim:
                inventory[key] = url
                page_count += 1
        if not page_count:
            raise SourceError("inventory_unrecognized")
        next_url = official_url(next_link, next_url) if next_link else None
    return inventory
