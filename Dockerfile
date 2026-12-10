FROM nginx:alpine

WORKDIR /usr/share/nginx/html

# -------------------------
# Copy web application
# -------------------------
RUN rm -rf /usr/share/nginx/html/*

COPY webapp/ /usr/share/nginx/html/

# -------------------------
# Nginx configuration
# -------------------------
EXPOSE 80

CMD ["nginx", "-g", "daemon off;"]
