#!/bin/bash
lfs setstripe -E 1G --stripe-count 1  --stripe-unit 1M --stripe-index -1 \
              -E 8G --stripe-count 8  --stripe-unit 1M --stripe-index -1 \
              -E -1 --stripe-count 24 --stripe-unit 1M --stripe-index -1 \
              <directory1> <directory2>
